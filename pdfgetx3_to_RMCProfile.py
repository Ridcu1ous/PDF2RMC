#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Material-independent PDFgetX3 -> RMCProfile 6.7.9 X-ray converter.

Standard PDFgetX3 normalization: <f>^2. Set the matching X-ray RMC
NORMALIZATION_TYPE explicitly. This is NOT a neutron/electron converter.
.sq: S(Q)-1; .fq: F_PDF(Q)/Q; .gr: unchanged D-type reduced PDF.
No form factors, density, instrument settings, or structural restraints are
inferred or changed. See README.md for the exact conventions and limits.
Python 3.8+, standard library only.
"""
import argparse
import bisect
import glob
import hashlib
import json
import math
import os
import re
import statistics
import sys
import tempfile
from pathlib import Path

VERSION = '2.0.0'
SUPPORTED = {'.sq', '.fq', '.gr'}
SUFFIX = {'.sq': '_fromSQ_RMC.fq', '.fq': '_fromFQ_RMC.fq', '.gr': '_as_Dr_RMC.dr'}
METADATA_KEYS = {'composition', 'wavelength', 'dataformat', 'qmin', 'qmax',
                 'qmaxinst', 'rmin', 'rmax', 'rstep', 'rpoly', 'bgscale',
                 'backgroundfile', 'mode', 'radiation', 'radiation_type'}
RMC_NAME = re.compile(r'_(?:fromSQ_RMC|fromFQ_RMC|as_Dr_RMC)$', re.I)


class AlreadyRMC(ValueError):
    pass


def warn(msg):
    print('WARNING: ' + msg, file=sys.stderr)


def number(s):
    return float(s.replace('D', 'E').replace('d', 'e'))


def read_pdfgetx3(path):
    """Read the first two columns, plus recognizable header parameters."""
    raw = path.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    # PDFgetX3 output is normally ASCII/UTF-8; tolerate legacy header encodings.
    content = raw.decode('utf-8-sig', errors='replace')
    rows, metadata = [], {}
    first_nonblank = True
    extra = False
    for lineno, rawline in enumerate(content.splitlines(), 1):
        line = rawline.strip()
        if not line:
            continue
        if first_nonblank:
            first_nonblank = False
            if re.fullmatch(r'\+?\d+', line) and int(line) > 0:
                raise AlreadyRMC('first nonblank line is a positive point count; likely RMC format')
        if not rows:
            head = re.sub(r'^(?:[#%!;@]+|//)\s*', '', line).strip()
            m = re.match(r'([A-Za-z_][\w]*)\s*=\s*(.*)$', head)
            if m and m.group(1).lower() in METADATA_KEYS:
                metadata[m.group(1).lower()] = m.group(2).strip()
        if line.startswith(('#', '%', '!', ';', '@', '//')):
            continue
        line = re.split(r'\s+(?:#|%|!|;|//)', line, maxsplit=1)[0].strip()
        parts = [p for p in re.split(r'[\s,]+', line) if p]
        try:
            x, y = number(parts[0]), number(parts[1])
        except (ValueError, IndexError):
            if rows:
                raise ValueError(f'line {lineno}: malformed row inside numeric data')
            continue
        if not (math.isfinite(x) and math.isfinite(y)):
            raise ValueError(f'line {lineno}: NaN or infinity')
        if rows and x <= rows[-1][0]:
            raise ValueError(f'line {lineno}: axis is not strictly increasing')
        rows.append((x, y))
        extra = extra or len(parts) > 2
    if len(rows) < 3:
        raise ValueError('fewer than three numeric points')
    for key in ('mode', 'radiation', 'radiation_type'):
        if re.search(r'neutron|electron', metadata.get(key, ''), re.I):
            raise ValueError(f'non-X-ray input indicated by header {key}; not supported')
    if extra:
        warn(f'{path.name}: extra columns ignored; uncertainties/form factors are not propagated')
    return rows, metadata, digest


def target_values(rows, ext, name):
    # Transform before interpolation so both reciprocal inputs use the same
    # physical ordinate. In particular interp(F/Q) != interp(F)/Q.
    if ext == '.gr':
        if rows[0][0] < 0:
            raise ValueError('negative r is not supported for a radial PDF')
        return rows
    good = [(q, s - 1.0 if ext == '.sq' else s / q)
            for q, s in rows if q > 0]
    if len(good) != len(rows):
        warn(f'{name}: removed {len(rows)-len(good)} Q<=0 point(s)')
    if len(good) < 3:
        raise ValueError('fewer than three positive-Q points')
    if any(not math.isfinite(y) for _, y in good):
        raise ValueError('nonfinite ordinate after conversion')
    return good


def interp(rows, x, xs):
    if x < xs[0] or x > xs[-1]:
        raise ValueError('interpolation outside original data')
    j = bisect.bisect_left(xs, x)
    if j == 0 or xs[j] == x:
        return rows[j][1]
    a, b = rows[j-1], rows[j]
    t = (x-a[0])/(b[0]-a[0])
    return a[1]*(1-t) + b[1]*t


def prepare_grid(rows, minimum, maximum, step, strict, allow_gaps, name):
    xs = [p[0] for p in rows]
    diffs = [b-a for a,b in zip(xs, xs[1:])]
    native = statistics.median(diffs)
    low = xs[0] if minimum is None else minimum
    high = xs[-1] if maximum is None else maximum
    # Q=0 is already removed; allow explicit zero lower bound to mean all
    # available positive data only if the caller has adjusted it beforehand.
    if high <= low:
        raise ValueError('maximum must be greater than minimum')
    slack = max(1e-10, 0.5*native)
    if low < xs[0]:
        if xs[0]-low > slack:
            raise ValueError(f'minimum {low:g} below available data {xs[0]:g}')
        print(f'INFO: {name}: minimum {low:g} clipped to {xs[0]:g}')
        low = xs[0]
    if high > xs[-1]:
        if high-xs[-1] > slack:
            raise ValueError(f'maximum {high:g} above available data {xs[-1]:g}')
        print(f'INFO: {name}: maximum {high:g} clipped to {xs[-1]:g}')
        high = xs[-1]
    if high <= low:
        raise ValueError('empty range after clipping')
    relevant = [d for a,b,d in zip(xs,xs[1:],diffs) if a < high and b > low]
    if relevant and max(relevant) > 1.75*native:
        message = (f'large input gap: largest step {max(relevant):.8g}, '
                   f'median native step {native:.8g}')
        if not allow_gaps:
            raise ValueError(message + '; inspect data or explicitly use --allow-gaps')
        warn(f'{name}: {message}; interpolation across gap explicitly allowed')
    selected = [(x,y) for x,y in rows if low <= x <= high]
    if step is None:
        if len(selected) < 3:
            raise ValueError('fewer than three measured points in requested range')
        d = [b[0]-a[0] for a,b in zip(selected,selected[1:])]
        step = statistics.median(d)
        dev = max(abs(v-step) for v in d)
        tol = max(1e-10, step*1e-7)
        if dev <= tol:
            return selected, step, False
        if strict:
            raise ValueError(f'nonuniform grid (max spacing deviation {dev:.8g}); '
                             'remove --strict-grid or give an explicit step')
        low, high = selected[0][0], selected[-1][0]
        print(f'INFO: {name}: auto linear interpolation, step={step:.10g}')
    else:
        print(f'INFO: {name}: explicit linear interpolation, step={step:.10g}')
    n = int(math.floor((high-low)/step + 1e-9)) + 1
    if n < 3:
        raise ValueError('requested output grid has fewer than three points')
    if n > 5_000_000:
        raise ValueError('requested grid exceeds 5 million points; check step')
    output = []
    for i in range(n):
        x = low + i*step
        # A round-off-only endpoint overrun may be snapped to the endpoint.
        if x > high:
            if x-high > max(1e-12, step*1e-9):
                break
            x = high
        output.append((x, interp(rows, x, xs)))
    if len(output) < 3:
        raise ValueError('fewer than three points after interpolation')
    return output, step, True


def rmc_bytes(rows, title, step):
    # Preserve enough precision for both very small and ordinary grid steps.
    # Title stays ASCII even when a source filename contains non-ASCII text.
    title = title.replace('\r', ' ').replace('\n', ' ')
    title = title.encode('ascii', 'backslashreplace').decode('ascii')
    lines = [str(len(rows)), title]
    parsed_x = []
    for x,y in rows:
        sx, sy = f'{x:.16g}', f'{y:.16e}'
        if not math.isfinite(float(sy)):
            raise ValueError('nonfinite output ordinate')
        parsed_x.append(float(sx))
        lines.append(f'{sx} {sy}')
    tol = max(1e-10, step*1e-7)
    if any(b <= a or abs((b-a)-step) > tol for a,b in zip(parsed_x,parsed_x[1:])):
        raise ValueError('output axis cannot be represented as an increasing regular grid')
    return ('\n'.join(lines)+'\n').encode('ascii')


def atomic_write(path, payload, force):
    """Never leave a partial final file; reject stale output unless requested."""
    if path.exists():
        if path.read_bytes() == payload:
            return 'unchanged'
        if not force:
            raise FileExistsError(f'{path}: exists with different contents; use --force or another output directory')
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = None
    try:
        with tempfile.NamedTemporaryFile(dir=str(path.parent), prefix='.rmc_tmp_', delete=False) as f:
            tmp = Path(f.name)
            f.write(payload)
        if path.exists() and not force:
            raise FileExistsError(f'{path}: output appeared during writing; not overwritten')
        os.replace(tmp, path)
    finally:
        if tmp is not None and tmp.exists():
            tmp.unlink()
    return 'written'


def expand_inputs(items, recursive, outdir):
    paths = {}
    for item in items:
        # A literal path containing [] must take precedence over glob expansion.
        p = Path(item).expanduser()
        matches = [p] if p.exists() else [Path(x) for x in glob.glob(str(p), recursive=recursive)]
        if not matches:
            raise ValueError(f'input not found: {item}')
        for p in sorted(matches):
            candidates = (p.rglob('*') if recursive else p.iterdir()) if p.is_dir() else [p]
            for f in candidates:
                if not f.is_file() or f.suffix.lower() not in SUPPORTED:
                    continue
                if RMC_NAME.search(f.stem):
                    print(f'SKIP generated RMC filename: {f}')
                    continue
                if p.is_dir() and ('RMC_converted' in f.relative_to(p).parts[:-1]
                                   or (outdir and outdir.resolve() != p.resolve()
                                       and p.resolve() in outdir.resolve().parents
                                       and outdir.resolve() in f.resolve().parents)):
                    continue
                paths[str(f.resolve())] = f.resolve()
    if not paths:
        raise ValueError('no eligible .sq/.fq/.gr files found')
    return list(paths.values())


def consistency(samples):
    """Compare converted physical functions on overlapping original grids."""
    results = []
    for (folder, stem), items in sorted(samples.items()):
        if '.sq' not in items or '.fq' not in items:
            continue
        sq, fq = items['.sq'], items['.fq']
        xx = [x for x,_ in fq]
        pairs = [(x,y) for x,y in sq if xx[0] <= x <= xx[-1]]
        if not pairs:
            warn(f'{stem}: .sq/.fq have no overlapping positive Q points')
            continue
        err = max(abs(y-interp(fq,x,xx)) for x,y in pairs)
        results.append({'folder':folder,'stem':stem,'points':len(pairs),'max_abs_error':err})
        msg = f'{stem}: max |(S-1)-(F/Q)| = {err:.6g} on {len(pairs)} overlapping point(s)'
        if err > 1e-3:
            warn(msg + '; check source and sampling (not a scale calibration)')
        else:
            print('CHECK: ' + msg)
    return results


def main(argv=None):
    ap = argparse.ArgumentParser(description='PDFgetX3 -> RMCProfile 6.7.9 X-ray; material independent. Output uses <f>^2 convention.')
    ap.add_argument('inputs', nargs='+', help='files, folders or glob patterns (.sq/.fq/.gr)')
    ap.add_argument('-o','--outdir', type=Path, help='one flat output directory; default: RMC_converted in each source folder')
    for axis in ('q','r'):
        ap.add_argument('--'+axis+'min', type=float, help=f'lower {axis} bound')
        ap.add_argument('--'+axis+'max', type=float, help=f'upper {axis} bound')
        ap.add_argument('--d'+axis, type=float, help=f'explicit uniform {axis} step')
    ap.add_argument('--strict-grid', action='store_true', help='reject automatic interpolation; explicit --dq/--dr still allowed')
    ap.add_argument('--allow-gaps', action='store_true', help='explicitly permit interpolation across large missing-data gaps')
    ap.add_argument('--recursive', action='store_true', help='scan subdirectories and enable ** globbing')
    ap.add_argument('--force', action='store_true', help='replace differing existing outputs')
    ap.add_argument('--report', type=Path, help='optional JSON audit report (source hashes, grids, conventions and checks)')
    ap.add_argument('--version', action='version', version=VERSION)
    args = ap.parse_args(argv)
    for axis in ('q','r'):
        lo,hi,step = (getattr(args, k) for k in (axis+'min',axis+'max','d'+axis))
        if any(v is not None and not math.isfinite(v) for v in (lo,hi,step)):
            ap.error('range limits and steps must be finite')
        if any(v is not None and v < 0 for v in (lo,hi)) or (step is not None and step <= 0):
            ap.error('bounds must be nonnegative and steps positive')
        if lo is not None and hi is not None and hi <= lo:
            ap.error('maximum must exceed minimum')
    try:
        paths = expand_inputs(args.inputs, args.recursive, args.outdir)
        outputs = {}
        source_set = {p.resolve() for p in paths}
        for p in paths:
            folder = args.outdir if args.outdir else p.parent/'RMC_converted'
            out = (folder/(p.stem+SUFFIX[p.suffix.lower()])).resolve()
            if out in outputs or out in source_set:
                raise ValueError(f'output collision at {out}; use separate output directories')
            outputs[out] = p
        if args.report and args.report.resolve() in (source_set | set(outputs)):
            raise ValueError('report would overwrite a source or converted file')
    except (ValueError,OSError) as exc:
        print(f'ERROR: {exc}', file=sys.stderr)
        return 1
    records, samples = [], {}
    failures = written = skipped = 0
    print('RMC X-ray convention: NORMALIZATION_TYPE :: <f>^2')
    for out,p in outputs.items():
        ext = p.suffix.lower()
        rec = {'source':str(p),'output':str(out),'source_type':ext}
        records.append(rec)
        try:
            original, meta, digest = read_pdfgetx3(p)
            rec.update(source_sha256=digest,source_metadata=meta,source_points=len(original),
                       source_range=[original[0][0],original[-1][0]])
            rows = target_values(original,ext,p.name)
            if ext == '.gr':
                lo,hi,step = args.rmin,args.rmax,args.dr
                definition = 'D-type reduced PDF = PDFgetX3 G(r); no new FT; check X-ray scale and Q window'
            else:
                lo,hi,step = args.qmin,args.qmax,args.dq
                if lo == 0 and original[0][0] <= 0:
                    lo = rows[0][0]
                    print(f'INFO: {p.name}: Qmin=0 adjusted to first positive Q {lo:g}')
                definition = 'X-ray F(Q)=S(Q)-1; NORMALIZATION_TYPE=<f>^2'
                if ext == '.fq' and rows[0][0] < 0.1 and (lo is None or lo < 0.1):
                    warn(f'{p.name}: F/Q at very small Q can amplify noise')
            grid, used_step, resampled = prepare_grid(rows,lo,hi,step,args.strict_grid,args.allow_gaps,p.name)
            title = definition + '; source: ' + p.name
            payload = rmc_bytes(grid,title,used_step)
            status = atomic_write(out,payload,args.force)
            rec.update(status=status,definition=definition,points=len(grid),range=[grid[0][0],grid[-1][0]],
                       step=used_step,resampled=resampled,output_sha256=hashlib.sha256(payload).hexdigest())
            if status == 'written':
                written += 1
            else:
                skipped += 1
            print(f'{status.upper()}: {p.name} -> {out}\n    n={len(grid)} range={grid[0][0]:.10g}..{grid[-1][0]:.10g} step={used_step:.10g}')
            if ext != '.gr':
                samples.setdefault((str(p.parent),p.stem),{})[ext] = rows
                # PDFgetX3 header qmax defines G(r), not necessarily the actual
                # stored S/F(Q) extent. Never silently crop to header settings.
                try:
                    header_max = number(meta['qmax'].split()[0])
                    if grid[-1][0] > header_max + 0.5*used_step:
                        warn(f'{p.name}: output Qmax exceeds PDFgetX3 Fourier qmax={header_max:g}; set --qmax explicitly if matching .gr')
                except (KeyError,ValueError,IndexError):
                    pass
        except AlreadyRMC as exc:
            skipped += 1
            rec.update(status='skipped_existing_rmc',reason=str(exc))
            print(f'SKIP: {p.name}: {exc}')
        except (ValueError,OSError,OverflowError) as exc:
            failures += 1
            rec.update(status='error',reason=str(exc))
            print(f'ERROR: {p.name}: {exc}',file=sys.stderr)
    checks = consistency(samples)
    if args.report:
        report = {'version':VERSION,'workflow':'RMCProfile 6.7.9 X-ray','normalization':'<f>^2',
                  'options':{k:str(v) if isinstance(v,Path) else v for k,v in vars(args).items()},
                  'files':records,'sq_fq_checks':checks,'written':written,'skipped':skipped,'failures':failures}
        try:
            atomic_write(args.report.resolve(),(json.dumps(report,ensure_ascii=False,indent=2)+'\n').encode('utf-8'),args.force)
        except (ValueError,OSError) as exc:
            print(f'ERROR: report: {exc}',file=sys.stderr)
            failures += 1
    print(f'Done: {written} written, {skipped} skipped/unchanged, {failures} failure(s).')
    return 1 if failures else 0


if __name__ == '__main__':
    sys.exit(main())
