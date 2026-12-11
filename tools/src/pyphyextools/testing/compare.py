#!/usr/bin/env python3

"""Compare variables and files between user and reference outputs."""

import argparse
import difflib
import hashlib
import os
import re
import shutil
import sys
import warnings

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy
import xarray as xr

from pyphyextools import run_command

os.environ['NUMEXPR_MAX_THREADS'] = '1'
warnings.filterwarnings("ignore", message="Duplicate dimension names present")

# List of budgets groups to compare
avail_groups = [
    'Stations/sta1',
    'LES_budgets/Miscellaneous/Cartesian/Not_time_averaged/Not_normalized/cart/',
    'LES_budgets/Mean/Cartesian/Not_time_averaged/Not_normalized/cart/',
    'LES_budgets/Resolved/Cartesian/Not_time_averaged/Not_normalized/cart/',
    'LES_budgets/Subgrid/Cartesian/Not_time_averaged/Not_normalized/cart/',
    'LES_budgets/Surface/Cartesian/Not_time_averaged/Not_normalized/cart/',
    'LES_budgets/BU_KE/Cartesian/Not_time_averaged/Not_normalized/cart/',
    'LES_budgets/BU_THL2/Cartesian/Not_time_averaged/Not_normalized/cart/',
    'LES_budgets/BU_WTHL/Cartesian/Not_time_averaged/Not_normalized/cart/',
    'LES_budgets/BU_RT2/Cartesian/Not_time_averaged/Not_normalized/cart/',
    'LES_budgets/BU_WRT/Cartesian/Not_time_averaged/Not_normalized/cart/',
    'LES_budgets/BU_THLR/Cartesian/Not_time_averaged/Not_normalized/cart/',
    'Budgets/TH', 'Budgets/UU', 'Budgets/WW',
    'Budgets/RV', 'Budgets/RI', 'Budgets/RC',
    'Budgets/RG', 'Budgets/RS', 'Budgets/RH', 'Budgets/TK',
]


def compareBACKUPFiles(file_user, file_ref):
    """Compare all variables in two BACKUP NetCDF files."""
    status = 0
    da = xr.open_dataset(file_user)
    da2 = xr.open_dataset(file_ref)
    JPHEXT = 1
    JPVEXT = 1
    ni = len(da['ni'])
    nj = len(da['nj'])
    nk = len(da['level'])
    variables = list(da.keys())
    for var in [var for var in variables if da[var].dtype.char != 'S']:
        if da[var].ndim == 4:  # Variables time, level, nj, ni
            s = (0, slice(JPVEXT, nk - JPVEXT),
                 slice(JPHEXT, nj - JPHEXT),
                 slice(JPHEXT, ni - JPHEXT))
            ecart_min = float(da2[var][s].min()) - float(da[var][s].min())
            ecart_moy = float(da2[var][s].mean()) - float(da[var][s].mean())
            ecart_max = float(da2[var][s].max()) - float(da[var][s].max())
        elif da[var].ndim == 3 and da['L2D'] == 0:  # Variables time, nj, ni
            s = (0, slice(JPHEXT, nj - JPHEXT),
                 slice(JPHEXT, ni - JPHEXT))
            ecart_min = float(da2[var][s].min()) - float(da[var][s].min())
            ecart_moy = float(da2[var][s].mean()) - float(da[var][s].mean())
            ecart_max = float(da2[var][s].max()) - float(da[var][s].max())
        elif da[var].ndim == 3 and da['L2D'] == 1:  # Variables time, level, nj or ni (2D simulation)
            nij = len(da['ni']) if len(da['ni']) > len(da['nj']) else len(da['nj'])
            s = (0, slice(JPVEXT, nk - JPVEXT),
                 slice(JPHEXT, nij - JPHEXT))
            ecart_min = float(da2[var][s].min()) - float(da[var][s].min())
            ecart_moy = float(da2[var][s].mean()) - float(da[var][s].mean())
            ecart_max = float(da2[var][s].max()) - float(da[var][s].max())
        else:
            ecart_min = float(da2[var].min()) - float(da[var].min())
            ecart_moy = float(da2[var].mean()) - float(da[var].mean())
            ecart_max = float(da2[var].max()) - float(da[var].max())
        if ecart_min != 0 or ecart_moy != 0 or ecart_max != 0:
            status += 1
            print(var, ecart_min, ecart_moy, ecart_max)
    return status


def compareTSERIESFiles(file_user, file_ref, tol_ad=1E-12):
    """Compare all variables in two diachronic (time series) NetCDF files,
    including group comparison."""
    status = 0
    da = xr.open_dataset(file_user)
    da2 = xr.open_dataset(file_ref)
    variables = list(da.keys())
    JPVEXT = 1
    for var in variables:
        if isinstance(da2[var], str) and not da2[var].dtype.startswith('|S'):
            ecart_min = float(da2[var].min()) - float(da[var].min())
            ecart_moy = float(da2[var].mean()) - float(da[var].mean())
            ecart_max = float(da2[var].max()) - float(da[var].max())
            if ecart_min != 0 or ecart_moy != 0 or ecart_max != 0:
                status += 1
                print(var, ecart_min, ecart_moy, ecart_max)
    for grp in avail_groups:
        try:
            da = xr.open_dataset(file_user, group=grp)
            da2 = xr.open_dataset(file_ref, group=grp)
            variables = list(da.keys())
            for var in variables:
                if 'level_les' in da:
                    nk = len(da['level_les'])
                    s = (slice(None), slice(None, nk - JPVEXT))
                    ecart_min = float(da2[var][s].min()) - float(da[var][s].min())
                    ecart_moy = float(da2[var][s].mean()) - float(da[var][s].mean())
                    ecart_max = float(da2[var][s].max()) - float(da[var][s].max())
                    if ecart_min != 0 or ecart_moy != 0 or ecart_max != 0:
                        status += 1
                        print(var, ecart_min, ecart_moy, ecart_max)
                else:
                    ecart_min = float(da2[var][:].min()) - float(da[var][:].min())
                    ecart_moy = float(da2[var][:].mean()) - float(da[var][:].mean())
                    ecart_max = float(da2[var][:].max()) - float(da[var][:].max())
                    if (abs(ecart_min) >= tol_ad or abs(ecart_moy) >= tol_ad
                            or abs(ecart_max) >= tol_ad):
                        status += 1
                        print(grp, var, ecart_min, ecart_moy, ecart_max)
        except OSError:  # Missing group
            pass
    return status


def comp_DDH(filename1, filename2, output_fig, tol_ad=3E-7, tol_rd=1.E-6, verbose=False):
    """Compare two DDH files field by field, with optional plots of differences."""
    import epygram
    epygram.init_env()

    if filename1 != filename2:
        r1 = epygram.formats.resource(filename1, 'r')
        r2 = epygram.formats.resource(filename2, 'r')

        l1 = set(r1.listfields())
        l2 = set(r2.listfields())
        pb_var = len(l1.symmetric_difference(l2)) != 0

        def comp(fid, v1, v2):
            t = numpy.all(v1 == v2)
            toplt = False
            if not t:
                if verbose:
                    print(fid, ':')
                if numpy.array(v1).ndim == 0:
                    v1 = numpy.array([v1])
                    v2 = numpy.array([v2])
                for i in range(len(v1)):
                    if v1[i] - v2[i] != 0.:
                        ad = v1[i] - v2[i]
                        rd = 200 * (v1[i] - v2[i]) / (v1[i] + v2[i])
                        if verbose:
                            print("   v1={v1}, v2={v2}, diff={ad}, rdiff={rd}".format(
                                v1=v1[i], v2=v2[i], ad=ad, rd=rd))
                        if abs(ad) > tol_ad and abs(rd) > tol_rd:
                            if verbose:
                                print("  ==> plot")
                            toplt = True
            return fid if toplt else None

        toplt = []
        for fid in [fid for fid in l1.intersection(l2) if fid != 'DOCFICHIER']:
            v1 = r1.readfield(fid)
            v2 = r2.readfield(fid)
            if isinstance(v1, epygram.base.FieldSet):
                for i in range(len(v1)):
                    toplt.append(comp(fid, v1[i].getdata(), v2[i].getdata()))
            else:
                toplt.append(comp(fid, v1.getdata(), v2.getdata()))
        toplt = [fid for fid in toplt if fid is not None]
        pb_val = len(toplt) > 0
        if pb_val and output_fig is not None and len(output_fig) > 0:
            ncols, nrows = min(10, len(toplt)), 1 + (len(toplt) - 1) // 10
            figure, ax = plt.subplots(ncols=ncols, nrows=nrows,
                                      figsize=(5 * ncols, 10 * nrows), squeeze=False)
            ax = ax.flatten()
            figure.suptitle(filename1 + ' ' + filename2)
            for ifid, fid in enumerate(toplt):
                v1 = r1.readfield(fid)
                v2 = r2.readfield(fid)
                assert len(v1) == len(v2)
                for i in range(len(v1)):
                    ad = v1[i].getdata() - v2[i].getdata()
                    ax[ifid].plot(v1[i].getdata(), v1[i].geometry.vcoordinate.levels,
                                  label='v1')
                    ax[ifid].plot(v2[i].getdata(), v2[i].geometry.vcoordinate.levels,
                                  label='v2')
                    ax[ifid].legend()
                    ax[ifid].twiny().plot(ad, v1[i].geometry.vcoordinate.levels,
                                          label='diff', color='black', ls=':')
                    ad_abs = numpy.abs(ad)
                    rd = (200 * numpy.abs(v1[i].getdata() - v2[i].getdata())
                          / numpy.abs(v1[i].getdata() + v2[i].getdata()))
                    rd = rd[ad_abs != 0.].max()
                    ad_abs = ad_abs.max()
                    ax[ifid].set_title(f"{fid}:\nmax_ad={ad_abs}\nmax_rd={rd}%")
            figure.savefig(output_fig[0])
            for filename in output_fig[1:]:
                shutil.copyfile(output_fig[0], filename)
        if pb_var and pb_val:
            message = "Variables are different and values of common variables are also different"
        elif pb_var:
            message = "Variables are different but values of common variables are equal"
        elif pb_val:
            message = "Values are different"
        else:
            message = ""
        if pb_val and output_fig is not None and len(output_fig) > 0:
            message += ", plot is available in the following file(s): " + ', '.join(output_fig)
    else:
        pb_var = False
        pb_val = False
        message = ""

    print(message)
    return 1 if pb_var or pb_val else 0


default_spnorms = 'VORTICITY,DIVERGENCE,TEMPERATURE,KINETIC ENERGY'
default_gpnorms = 'HUMI.SPECIFI,CLOUD_WATER,ICE_CRYSTAL,CLOUD_FRACTI'


def comp_NODE(f1, f2, spnorms=None, gpnorms=None, norm_max_diff=0.050000):
    """
    Adapted from the Ryad's diffNODE.001_01
    :param f1, f2: filenames to compare
    :param spnorms: coma separated list of spectral variables. '' to not
                    compare spectral norms. None to use the default
                    (""" + default_spnorms + """)
    :param gpnorms: coma separated list of gridpoint variables. '' to not
                    compare gridpoint norms. None to use the default
                    (""" + default_gpnorms + """)
    :param norm_max_diff: maximum difference allowed
    """

    if spnorms is None:
        spnorms = default_spnorms
    if gpnorms is None:
        gpnorms = default_gpnorms
    opts = {'spnorms': spnorms.split(','),
            'gpnorms': gpnorms.split(','),
            'norm_max_diff': norm_max_diff}

    def xave(f):
        with open(f, 'r', encoding='utf-8') as fh:
            gpregs = []
            if opts['gpnorms']:
                if len(opts['gpnorms']) == 1 and opts['gpnorms'][0] == '*':
                    gpregs = [re.compile(r'^\s*GPNORM\s+\b(\S+)\b')]
                else:
                    gpregs = [re.compile(rf'^\s*GPNORM\s+\b({re.escape(gp)})\b')
                              for gp in opts['gpnorms']]
            x = []
            for line in fh:
                line = line.strip()
                if re.match(r'^\s*GPNORM\s+', line):
                    for gpreg in gpregs:
                        match = gpreg.match(line)
                        if match:
                            F = match.group(1)
                            line = next(fh)
                            if not re.match(r'\s*AVE\s+', line):
                                continue
                            line = line.strip().lstrip('AVE')
                            values = line.split()
                            x.extend([[F, value] for value in values])
                            break
                elif re.match(r'^\s*SPECTRAL\s+NORMS\s+-\s+', line):
                    spnormk = []
                    spnormv = []
                    while True:
                        line = next(fh)
                        if not re.match(r'\s+LEV\s+', line):
                            break
                        index = {spnorm: line.find(spnorm) for spnorm in opts['spnorms']}
                        index = {k: v for (k, v) in index.items() if v > 0}
                        spnormk = sorted(
                            [sp for sp in opts['spnorms'] if sp in index.keys()],
                            key=lambda spnorm: index[spnorm] if index[spnorm] >= 0
                            else float('inf'))
                        line = next(fh)
                        if not re.match(r'\s+AVE\s+', line):
                            break
                        spnormv = line.split()[1:] #'1:' to remove 'AVE'
                        for spnormk, spnormv in zip(spnormk, spnormv):
                            x.append([spnormk, spnormv])
            return x

    def center(s, n):
        i = 0
        while len(s) < n:
            s = f" {s}" if i % 2 else f"{s} "
            i += 1
        return s

    def main(f1, f2):
        fx1 = xave(f1)
        fx2 = xave(f2)

        title = "************* NORMS DIFFERENCES *************"
        print(center(title, 118))
        print(center('=' * len(title), 118))
        print()

        x = [[]]
        diff = {}
        zero = 0
        numb = 0

        tag1 = "NORMDIFF"
        tag2 = "NORMSTAT"

        nout = 0
        while fx1 and fx2:
            (field1, x1) = fx1.pop(0)
            (field2, x2) = fx2.pop(0)

            if field1 != field2:
                return 1

            x1, x2 = x1.strip(), x2.strip()
            if x1 and x2:
                dx = float(x1) - float(x2)
                dr = (2 * dx) / (float(x1) + float(x2)) if float(x1) + float(x2) > 0 else 0.0

                sdx = '{:17.9e}'.format(dx)
                sdr = '{:17.9e}'.format(dr)

                dx = float(sdx)
                dr = float(sdr)

                x[-1].append(
                    " {} | {:20} | {:17.9e}  |  {:17.9e}  |  {:17}  |  {:17} {}\n".format(
                        tag1, center(field1, 20), float(x1), float(x2), sdx, sdr,
                        '*' if dr > opts['norm_max_diff'] else ''))

                nout += 1 if abs(dr) > opts['norm_max_diff'] else 0

                if abs(dr) > 0:
                    n = int(numpy.floor((numpy.log(abs(dr)) / numpy.log(10))))
                    diff[n] = diff.get(n, 0) + 1
                else:
                    zero += 1

                numb += 1
            else:
                x.append([])

        print(" {} |                      |{:19} | {:19} | {:19} | {:19}".format(
            tag1, center("NORM(REF)", 19), center("NORM(EXP)", 19),
            center("NORM(REF)-NORM(EXP)", 19), center("(NORM(REF)-NORM(EXP))", 19)))

        print(" {} |                      |{:19} | {:19} | {:19} | {:19}".format(
            tag1, '', '', '', center("/NORM(REF)", 19)))

        for i in range(len(x)):
            if not x[i]:
                break
            print("".join(x[i]))

        print("\n")

        diff_cumul = 0
        perc_cumul = 0
        for n1 in sorted(diff.keys()):
            n2 = n1 + 1
            diff_val = diff[n1]
            perc = 100 * diff_val / numb
            diff_cumul += diff_val
            perc_cumul += perc
            print(" {} | {:3d} .. {:3} | {:3d} / {:3d} | {:3d} / {:3d} | {:6.2f} %, {:6.2f} %\n".format(
                tag2, n1, n2, diff_val, numb, diff_cumul, numb, perc, perc_cumul))

        if nout:
            print("\n")
            text = "WARNING : SOME NORMS DIFFERENCES ARE OUTSIDE ALLOWED LIMIT OF {:6.2f} %\n".format(
                100 * opts['norm_max_diff'])
            print(text * 5)
        return nout

    return main(f1, f2)


def comp_binary(f1, f2, offset):
    """Compare two binary files using the cmp command with an optional offset."""
    # Python filecmp does not allow to specify an offset
    offset = [str(offset), str(offset)] if offset != 0 else []
    p = run_command(['cmp', f1, f2] + offset, check=False)
    if p.returncode != 0:
        print(p.stdout)
    return p.returncode


def comp_ncdump(f1, f2):
    """Compare the ncdump output from two NetCDF files."""
    ncdumps = [run_command(['ncdump', f]).stdout for f in (f1, f2)]
    ncdumps = ['\n'.join(l for l in d.splitlines() if not re.match(r'^\s+:history = .*;$', l))
               for d in ncdumps]
    diff = ''.join(difflib.unified_diff(
        *[ncdumps[i].splitlines(keepends=True) for i in (0, 1)]))
    if diff != '':
        print(diff)
    return 0 if ncdumps[0] == ncdumps[1] else 1


# Version of the result hash computation (hash_testprogs and hash_phyex1d functions): it must be
# incremented each time the normalisation or the hashed content changes, the hashes stored with
# an other version (--refHashFile option of the phyex-check_* tools) are then ignored
HASH_FORMAT = 1


def _normalized_testprogs(f):
    """Content of a testprogs output listing file, normalised for the comparison (and
    the hash): only the part starting at the first 'IBL' line is kept, without the
    timings; ValueError is raised if there is no 'IBL' line (failed execution...)"""
    with open(f, 'r', encoding='utf-8') as fd:
        s = fd.read()
    for p in (r'\.\.', r'~=', r'!='):
        s = re.sub(p, '', s)
    s = re.sub(r'\-0.00000E\+00([|\- ])', r' 0.00000E+00\1', s)
    s = re.sub(r'\n\sTotal time:.*\n', '\n', s)
    s = re.sub(r'IBL =[ ]*', 'IBL = ', s)
    result = s[s.index('IBL'):]
    if result[-1] == '\n':
        result = result[:-1]
    return result


def comp_testprogs(f1, f2):
    """Compare two testprogs output listing files."""
    r = _normalized_testprogs(f1) == _normalized_testprogs(f2)
    if not r:
        print(f"{f1} {f2} differ")
    return 0 if r else 1


def hash_testprogs(f):
    """Hash of a testprogs output listing file: two files have the same hash if, and only if,
    comp_testprogs considers them identical (ValueError is raised for a file without result)"""
    return hashlib.sha256(_normalized_testprogs(f).encode('utf-8')).hexdigest()


def comp_phyex1d(f1, f2):
    """Compare two phyex1d result files (hdf5 files written by phyex1d-exp_run): the
    datasets must be identical (same names, shapes, types and values, NaN values being
    considered equal). The attributes (description of the experiment) are compared but
    their differences are only reported; for paths (grid, case file...), which depend on
    the installation, only the file names are compared."""
    import h5py  # pylint: disable=import-outside-toplevel

    def attrs(obj):
        result = {}
        for k, v in obj.attrs.items():
            if isinstance(v, numpy.ndarray):
                v = v.tolist()
            elif isinstance(v, str) and os.sep in v:
                v = os.path.basename(v)
            result[k] = v
        return result

    status = 0
    with h5py.File(f1, 'r') as h1, h5py.File(f2, 'r') as h2:
        if attrs(h1) != attrs(h2):
            print(f"WARNING: the attributes of {f1} and {f2} differ (not taken into account)")
        names1, names2 = set(h1.keys()), set(h2.keys())
        for name in sorted(names1 ^ names2):
            print(f"Variable {name} is only present in {f1 if name in names1 else f2}")
            status += 1
        for name in sorted(names1 & names2):
            v1, v2 = h1[name][...], h2[name][...]
            if v1.shape != v2.shape or v1.dtype != v2.dtype:
                print(f"{name}: shape or type differ ({v1.shape}, {v1.dtype} and "
                      f"{v2.shape}, {v2.dtype})")
                status += 1
            elif not numpy.array_equal(v1, v2,
                                       equal_nan=numpy.issubdtype(v1.dtype, numpy.inexact)):
                if numpy.issubdtype(v1.dtype, numpy.number):
                    with numpy.errstate(invalid='ignore'):
                        diff = numpy.nanmax(numpy.abs(v1.astype(float) - v2.astype(float)))
                    print(f"{name}: values differ (maximum absolute difference: {diff})")
                else:
                    print(f"{name}: values differ")
                status += 1
    if status != 0:
        print(f"{f1} {f2} differ")
    return status


def comp_lmdz(f1, f2):
    """Compare two LMDZ 1D result files (phys.nc netCDF files): the variables (coordinates
    included) must be identical (same names, dimensions, types and values, NaN values being
    considered equal). The values are compared as stored in the files (no decoding of the
    times nor of the missing values). The global attributes are compared but their
    differences are only reported."""
    status = 0
    with xr.open_dataset(f1, decode_cf=False) as d1, xr.open_dataset(f2, decode_cf=False) as d2:
        if d1.attrs != d2.attrs:
            print(f"WARNING: the global attributes of {f1} and {f2} differ (not taken into account)")
        names1, names2 = set(d1.variables), set(d2.variables)
        for name in sorted(names1 ^ names2):
            print(f"Variable {name} is only present in {f1 if name in names1 else f2}")
            status += 1
        for name in sorted(names1 & names2):
            v1, v2 = d1[name], d2[name]
            if v1.dims != v2.dims or v1.shape != v2.shape or v1.dtype != v2.dtype:
                print(f"{name}: dimensions, shape or type differ ({v1.dims}, {v1.shape}, "
                      f"{v1.dtype} and {v2.dims}, {v2.shape}, {v2.dtype})")
                status += 1
                continue
            a1, a2 = v1.values, v2.values
            neq = a1 != a2  # points with different values (NaN values being equal)
            if numpy.issubdtype(a1.dtype, numpy.inexact):
                neq &= ~(numpy.isnan(a1) & numpy.isnan(a2))
            if numpy.any(neq):
                mess = f"{name}: values differ"
                if numpy.issubdtype(a1.dtype, numpy.number):
                    with numpy.errstate(invalid='ignore', over='ignore'):
                        diff = numpy.abs(a1.astype(float) - a2.astype(float))
                    # A NaN compared to a number counts as an infinite difference
                    diff = numpy.where(neq, numpy.nan_to_num(diff, nan=numpy.inf), 0.)
                    imax = numpy.unravel_index(numpy.argmax(diff), diff.shape)
                    maxdiff = 'NaN in only one file' if numpy.isinf(diff[imax]) else diff[imax]
                    mess += (f" (maximum absolute difference: {maxdiff}, at " +
                             ', '.join(f"{d}={i}" for d, i in zip(v1.dims, imax)))
                    if 'time' in v1.dims:
                        axis = v1.dims.index('time')
                        other = tuple(i for i in range(neq.ndim) if i != axis)
                        mess += (", first difference at time index "
                                 f"{int(numpy.argmax(numpy.any(neq, axis=other)))}")
                    mess += ")"
                print(mess)
                status += 1
    if status != 0:
        print(f"{f1} {f2} differ")
    return status


def hash_phyex1d(f):
    """Hash of a phyex1d result file: two files have the same hash if, and only if,
    comp_phyex1d considers them identical (names, shapes, types and values of the
    datasets; NaN values are all equal, -0. equals 0., the attributes are ignored)"""
    import h5py  # pylint: disable=import-outside-toplevel

    sha = hashlib.sha256()
    with h5py.File(f, 'r') as h:
        for name in sorted(h.keys()):
            v = h[name][...]
            if numpy.issubdtype(v.dtype, numpy.inexact):
                v = v.copy()
                v[v == 0] = 0  # -0. becomes 0.
                v[numpy.isnan(v)] = numpy.nan  # a single NaN representation
            if v.dtype.kind == 'O':  # variable length strings...
                data = repr(v.tolist()).encode('utf-8')
            else:
                data = numpy.ascontiguousarray(v).tobytes()
            sha.update(repr((name, v.dtype.str, v.shape, len(data))).encode('utf-8'))
            sha.update(data)
    return sha.hexdigest()


def main():
    """Parse command-line arguments and dispatch to the appropriate comparison function."""
    parser = argparse.ArgumentParser(
        description='Compare all the variables in the different files')
    parser.add_argument('--backup', metavar=('BACKUP_USER', 'BACKUP_REF'), nargs=2,
                        type=str, help="Backup files (user and reference)")
    parser.add_argument('--diac', metavar=('DIAC_USER', 'DIAC_REF'), nargs=2,
                        type=str, help="Diachronic .000 files (user and reference)")
    parser.add_argument('--ddh', nargs=2, metavar=('DDH_USER', 'DDH_REF'),
                        type=str, help="DDH files (user and reference)")
    parser.add_argument('--ddhplots', metavar='DDHPLOT', nargs='+',
                        help="Plot filenames for DDH differences")
    parser.add_argument('--node', nargs=2, metavar=('DDH_USER', 'DDH_REF'),
                        type=str, help="NODE files (user and reference) to compare norms")
    parser.add_argument('--binary', nargs=3, metavar=('BIN_USER', 'BIN_REF', 'OFFSET'),
                        type=str, help="Binary files (user and reference) and offset")
    parser.add_argument('--ncdump', nargs=2, metavar=('NC_USER', 'NC_REF'),
                        type=str, help="Netcdf files (user and reference) whose ncdump output"
                                       " must be compared")
    parser.add_argument('--testprogs', nargs=2, metavar=('LST_USER', 'LST_REF'),
                        type=str, help="Testprogs listing (user and ref)")
    parser.add_argument('--phyex1d', nargs=2, metavar=('HDF5_USER', 'HDF5_REF'),
                        type=str, help="phyex1d result files (user and ref)")
    parser.add_argument('--lmdz', nargs=2, metavar=('NC_USER', 'NC_REF'),
                        type=str, help="LMDZ 1D result files (phys.nc, user and ref)")
    parser.add_argument('--hash', nargs=2, metavar=('KIND', 'FILE'), type=str,
                        help="print the hash of a result file (KIND is testprogs or phyex1d)")
    args = parser.parse_args()

    totalstatus = 0
    if args.backup:
        status = compareBACKUPFiles(*args.backup)
        totalstatus += status
        print('status for backup files = ' + str(status))
    if args.diac:
        status = compareTSERIESFiles(*args.diac)
        totalstatus += status
        print('status for diachronic files = ' + str(status))
    if args.ddh:
        status = comp_DDH(*args.ddh, args.ddhplots)
        totalstatus += status
    if args.node:
        status = comp_NODE(*args.node, norm_max_diff=0.)
        totalstatus += status
    if args.binary:
        status = comp_binary(*args.binary)
        totalstatus += status
    if args.ncdump:
        status = comp_ncdump(*args.ncdump)
        totalstatus += status
        print('status for ncdump of files = ' + str(status))
    if args.testprogs:
        status = comp_testprogs(*args.testprogs)
        totalstatus += status
    if args.phyex1d:
        status = comp_phyex1d(*args.phyex1d)
        totalstatus += status
    if args.lmdz:
        status = comp_lmdz(*args.lmdz)
        totalstatus += status
    if args.hash:
        kind, filename = args.hash
        print({'testprogs': hash_testprogs, 'phyex1d': hash_phyex1d}[kind](filename))
    return totalstatus


if __name__ == "__main__":
    sys.exit(main())
