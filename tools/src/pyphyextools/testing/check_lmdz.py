"""Commit-check tool for the LMDZ model.

Compiles LMDZ using a specific commit for the externalised physics,
runs RICO and ARM-CU 1D cases.
"""

import glob as glob_mod
import json
import os
import re
import shutil
import sys
from pathlib import Path

from pyphyextools.testing.check_common import (
    CheckCommitBase, CheckCommitError, escape_commit, mvdiff, run_tool, timed)
from pyphyextools.testing.compare import comp_lmdz
from pyphyextools import run_command
from pyphyextools.prep_code import prep_code

# Result file of a 1D case, in the execution directory
RESULT_FILE = 'phys.nc'


class CheckCommitLmdz(CheckCommitBase):
    """Check a commit against the LMDZ reference."""

    default_expand = False
    default_shuman_trans = True
    default_buildSystem = 'fcm'
    alternative_buildSystem = 'make'

    def __init__(self, prepCodeOpts='', buildSys=None, **kwargs):
        super().__init__(**kwargs)
        self.defaultTest = ["rico"]
        self.allowedTests = ["rico", "arm_cu"]
        self.prepCodeOpts = prepCodeOpts
        self.buildSys = buildSys or self.default_buildSystem
        self.LMDZPACK = os.environ.get('LMDZPACK', os.path.expanduser('~/LMDZ/PHYEX'))
        self.version = None
        self.rad = None
        self.install_arg = None
        self.lmdzdir = None
        self.phyexdir = None
        self.phyexlmdzdir = None
        self.compilecmd = None
        self.link = 0
        self.L = 79

        if os.path.isdir(os.path.join(self.commit, 'src')):
            self.model_ready = False
            json_path = os.path.join(self.commit, 'src', 'phyex', 'lmdz_version.json')
        else:
            self.model_ready = True
            json_path = os.path.join(self.commit, 'lmdz_version.json')
        if os.path.isfile(json_path):
            with open(json_path, encoding='utf-8') as f:
                self.json_content = json.load(f)
        else:
            self.json_content = {}

        testing = self.json_content.get('testing', '')
        all_tests = []
        if testing:
            for t in self.allowedTests:
                ref = testing.get(t, '')
                if ref:
                    all_tests.append(t)
        if not self.tests:
            self.tests = list(self.defaultTest)
        elif 'ALL' in self.tests:
            expanded = []
            for t in self.tests:
                expanded.extend(all_tests if t == 'ALL' else [t])
            self.tests = expanded

        self.version = self.json_content.get('version', '')
        self.rad = self.json_content.get('rad', '')
        self.install_arg = self.json_content.get('install_arg', '')
        main_exe = "lmdz1d"
        self.lmdzdir = os.path.join(self.LMDZPACK, self.name, 'LMDZ')
        self.phyexdir = os.path.join(self.LMDZPACK, self.name, 'PHYEX')
        self.phyexlmdzdir = os.path.join(self.LMDZPACK, self.name, 'phyex-lmdz')
        self.compilecmd = (f"./compile -L {self.L} -rad {self.rad} "
                           f"-cosp 0 -main {main_exe}")

    @classmethod
    def parse_arguments(cls):
        """Build the argument parser, add LMDZ-specific args, parse and return the dict."""
        parser = super().parse_arguments()
        parser.description = (
            "Compile the LMDZ model using a specific commit for the "
            "externalised physics, run RICO and ARM-CU 1D cases")
        parser.add_argument('--prep_code-opts', dest='prepCodeOpts', default='',
                            help='options added to prep_code call')
        parser.add_argument(
            f'--no{cls.default_buildSystem}',
            action='store_const', dest='buildSys',
            const=cls.alternative_buildSystem,
            help=f'Do not use {cls.default_buildSystem}')
        args = parser.parse_args()
        return vars(args), cls._build_commitcmd(parser)

    def pack_creation(self):
        """Create the LMDZ pack via *install_lmdz.sh*."""
        packdir = os.path.join(self.LMDZPACK, self.name)

        if self.suppress and os.path.isdir(packdir):
            shutil.rmtree(packdir)

        if os.path.isdir(packdir) and self.onlyIfNeeded:
            self.packcreation = False  # To prevent pack_update from being executed
            return

        if os.path.isdir(packdir):
            raise CheckCommitError(
                f"Pack already exists ({packdir}),\n"
                "suppress it to be able to compile it again "
                "(or use the -s option to automatically suppress it)", 5)

        print(f"### Compilation of commit {self.commit}")
        os.makedirs(packdir, exist_ok=True)

        with open(os.path.join(packdir, 'arch-mylocal.env'), 'w', encoding='utf-8') as f:
            f.write('')

        with open(os.path.join(packdir, 'arch-mylocal.fcm'), 'w', encoding='utf-8') as f:
            f.write('%COMPILER            gfortran\n')
            f.write('%LINK                gfortran\n')
            f.write('%FPP                 cpp\n')
            f.write('%AR                  ar\n')
            f.write('%ARFLAGS             rU\n')
            f.write('%MAKE                make\n')
            f.write('%FPP_FLAGS           -P -traditional\n')
            f.write('%FPP_DEF             NC_DOUBLE\n')
            f.write('%BASE_FFLAGS          -cpp -ffree-line-length-0 -fdefault-real-8 '
                    '-DNC_DOUBLE\n')
            f.write('%PROD_FFLAGS         -O3 -fallow-argument-mismatch\n')
            f.write('%DEV_FFLAGS          -Wall -fbounds-check  -fallow-argument-mismatch\n')
            f.write(('%DEBUG_FFLAGS        -g3 -Wall -fbounds-check -ffpe-trap=invalid,zero,'
                     'overflow -O0 -fstack-protector-all -fbacktrace -finit-real=snan  '
                     '-fallow-argument-mismatch\n'))
            f.write('%MPI_FFLAGS\n')
            f.write('%OMP_FFLAGS\n')
            f.write('%BASE_LD\n')
            f.write('%MPI_LD\n')
            f.write('%OMP_LD\n')

        with open(os.path.join(packdir, 'arch-mylocal.path'), 'w', encoding='utf-8') as f:
            f.write('NETCDF_INCDIR="-I/usr/include"\n')
            f.write('NETCDF_LIBDIR=""\n')
            f.write('NETCDF_LIB="-lnetcdff -lnetcdf"\n\n')
            f.write('NETCDF95_INCDIR=-I$LMDGCM/../../include/\n')
            f.write('NETCDF95_LIBDIR=-L$LMDGCM/../../lib\n')
            f.write('NETCDF95_LIB=-lnetcdf95\n\n')
            f.write('IOIPSL_INCDIR="-I$LMDGCM/../../lib -I$LMDGCM/../IOIPSL/inc"\n')
            f.write('IOIPSL_LIBDIR="-L$LMDGCM/../../lib -L$LMDGCM/../IOIPSL/lib"\n')
            f.write('IOIPSL_LIB="-lioipsl"\n\n')
            f.write('XIOS_INCDIR="-I$LMDGCM/../XIOS/inc"\n')
            f.write('XIOS_LIBDIR="-L$LMDGCM/../XIOS/lib"\n')
            f.write('XIOS_LIB="-lxios -lstdc++"\n\n')
            f.write('ORCH_INCDIR="-I$LMDGCM/../../lib"\n')
            f.write('ORCH_LIBDIR="-L$LMDGCM/../../lib"\n\n')
            f.write('OASIS_INCDIR="-I$LMDGCM/../../oasis3-mct/BLD/build/lib/psmile.MPI1"\n')
            f.write('OASIS_LIBDIR="-L$LMDGCM/../../oasis3-mct/BLD/lib"\n')
            f.write('OASIS_LIB="-lpsmile.MPI1 -lscrip -lmct -lmpeu"\n\n')
            f.write('INCA_INCDIR="-I$LMDGCM/../INCA/build/inc"\n')
            f.write('INCA_LIBDIR="-L$LMDGCM/../INCA/build/lib"\n')
            f.write('INCA_LIB="-lchimie"\n')

        run_command([
            'wget', 'https://lmdz.lmd.jussieu.fr/pub/install_lmdz.sh',
            '-O', 'install_lmdz.sh'], cwd=packdir)
        run_command([
            'bash', 'install_lmdz.sh',
            '-v', self.version,
            *(self.install_arg.split() if self.install_arg else []),
            '-bench', '0',
            '-rad', self.rad,
            '-name', 'LMDZ',
            '-arch_dir', packdir,
            '-arch', 'mylocal'], cwd=packdir)

        run_command([
            'wget', 'https://lmdz.lmd.jussieu.fr/pub/1D/1D.tar.gz'], cwd=self.lmdzdir)
        run_command(['tar', 'xf', '1D.tar.gz'], cwd=self.lmdzdir)

    def pack_update(self):
        """Copy and prepare source files with *prep_code*."""
        packdir = os.path.join(self.LMDZPACK, self.name)

        if self.link:
            if self.packupdate:
                raise CheckCommitError(
                    "link option not compatible with the update option", 10)
            target = os.path.join(self.lmdzdir, 'modipsl', 'modeles', 'LMDZ',
                                  'libf', 'phylmd')
            phyex_glob = glob_mod.glob(os.path.expanduser('~/PHYEX/src/phyex/*/*'))
            for src in phyex_glob:
                os.symlink(src, os.path.join(target, os.path.basename(src)))
        else:
            if not os.path.isdir(packdir):
                raise CheckCommitError(
                    f"Pack directory doesn't exist ({packdir})", 9)

            if self.packupdate:
                shutil.move(os.path.join(packdir, 'PHYEX'),
                            os.path.join(packdir, 'PHYEXori'))
                shutil.rmtree(os.path.join(packdir, 'phyex-lmdz'))

            subs = ['turb', 'micro', 'aux']

            print(f"Copy {self.commit}")
            os.makedirs(os.path.join(packdir, 'PHYEX'), exist_ok=True)
            run_command(['scp', '-q', '-r', os.path.join(self.commit, 'src'),
                         os.path.join(packdir, 'PHYEX')])

            prep_kwargs = self._parse_prep_code_opts(self.prepCodeOpts)
            pyfortool_options = ['--removeACC']
            if self.useexpand:
                pyfortool_options.append('--mnhExpand')
            if self.useshumantrans:
                pyfortool_options.append('--shugradTransfo')
            if self.useexpand or self.useshumantrans:
                pyfortool_options.append('--splitLongLines')
            prep_code(
                directory=os.path.join(packdir, 'PHYEX'),
                model='lmdz',
                subs=subs,
                no_raise_on_coding_norms=True,
                pyfortool_options=pyfortool_options,
                **prep_kwargs)
            repo_url = self.json_content.get('phyex-lmdz-repo',
                                             'https://github.com/SebastienRietteMTO/phyex-lmdz.git')
            run_command(['git', 'clone', repo_url, 'phyex-lmdz'], cwd=packdir)
            repo_commit = self.json_content.get('phyex-lmdz-commit', 'main')
            run_command(['git', 'checkout', repo_commit],
                        cwd=os.path.join(packdir, 'phyex-lmdz'))
            if self.packupdate:
                #Update only modified files
                phyex_dir = os.path.join(packdir, 'PHYEX')
                for subdir in subs:
                    sdir = os.path.join(phyex_dir, subdir)
                    if not os.path.isdir(sdir):
                        continue
                    for fname in os.listdir(sdir):
                        fpath = os.path.join(sdir, fname)
                        if os.path.isfile(fpath):
                            mvdiff(fpath, os.path.join(packdir, 'PHYEXori', subdir, fname))
                shutil.rmtree(os.path.join(packdir, 'PHYEX'))
                shutil.move(os.path.join(packdir, 'PHYEXori'),
                            os.path.join(packdir, 'PHYEX'))
            else:
                #Put PHYEX source code in the LMDZ source tree
                target = os.path.join(self.lmdzdir, 'modipsl', 'modeles', 'LMDZ',
                                      'libf', 'phylmd')
                for subdir in os.listdir(self.phyexdir):
                    sub_full = os.path.join(self.phyexdir, subdir)
                    if os.path.isdir(sub_full):
                        for f in os.listdir(sub_full):
                            src = os.path.join(self.phyexdir, subdir, f)
                            dst = os.path.join(target, f)
                            if os.path.isfile(src):
                                if os.path.exists(dst):
                                    os.unlink(dst)
                                os.symlink(src, dst)
                sub_full = os.path.join(self.phyexlmdzdir, 'src')
                for f in os.listdir(sub_full):
                    src = os.path.join(sub_full, f)
                    dst = os.path.join(target, f)
                    if os.path.isfile(src):
                        if os.path.exists(dst):
                            os.unlink(dst)
                        os.symlink(src, dst)


        target = os.path.join(self.lmdzdir, 'modipsl', 'modeles', 'LMDZ', 'libf', 'phylmd')
        if not self.packupdate:
            shutil.copytree(
                target,
                os.path.join(os.path.dirname(target), 'phylmdorig'),
                dirs_exist_ok=True, symlinks=True)

        # Preparation of the phylmd directory for the compilation (shugrad.h
        # inclusion, renaming for make, ecrad files needed without ecrad),
        # done by a script of the phyex-lmdz repository
        prep_script = os.path.join(self.phyexlmdzdir, 'prep_phylmd.sh')
        if not os.path.isfile(prep_script):
            raise CheckCommitError(f"Script {prep_script} not found", 11)
        prep_cmd = ['bash', prep_script]
        if self.rad == 'ecrad':
            prep_cmd.append('--ecrad')
        if self.buildSys == 'make':
            prep_cmd.append('--make')
        prep_cmd.append(self.lmdzdir)
        run_command(prep_cmd)

    def _executables(self):
        """Possible locations of the LMDZ 1D executable, depending on the build system"""
        if self.buildSys == 'make':
            return [os.path.join(self.lmdzdir, '1D', 'bin', 'lmdz1d.e')]
        lmdz = os.path.join(self.lmdzdir, 'modipsl', 'modeles', 'LMDZ')
        return [os.path.join(lmdz, 'bin', f'lmdz1d_{self.L}_phylmd_{self.rad}_seq.e'),
                os.path.join(lmdz, f'lmdz1d_{self.rad}_L{self.L}.e')]

    def _executable(self):
        """LMDZ 1D executable (None if it does not exist)"""
        return next((ex for ex in self._executables() if os.path.isfile(ex)), None)

    @staticmethod
    def _symlink(src, dst):
        """Symbolic link, replacing an existing file or link (rerun in an existing directory)"""
        if os.path.lexists(dst):
            os.unlink(dst)
        os.symlink(src, dst)

    def compilation_step(self):
        """Compile LMDZ with the chosen build system."""
        if not self.onlyIfNeeded or self._executable() is None:
            print(f"### Compilation of commit {self.commit}")
            bin_dir = os.path.join(self.lmdzdir, '1D', 'bin')

            exec_names = [os.path.join(bin_dir, 'lmdz1d.e'),
                          os.path.join(self.lmdzdir, 'modipsl', 'modeles', 'LMDZ', 'bin',
                                       f'lmdz1d_{self.L}_phylmd_{self.rad}_seq.e')]
            for ex in exec_names:
                if os.path.isfile(ex):
                    os.remove(ex)

            if self.buildSys == 'fcm':
                compile_file = Path(bin_dir, 'compile')
                compile_file.write_text(
                    compile_file.read_text(encoding='utf-8').replace('fcm=0', 'fcm=1'),
                    encoding='utf-8')

            compile_cmd = self.compilecmd.split()
            run_command(compile_cmd, cwd=bin_dir,
                        out_path=os.path.join(self.lmdzdir, 'compilation.log'),
                        display='never', check=False)

            if self.buildSys == 'fcm':
                print("Using fcm, compilation exits with error even if everything is OK")

    def execution(self):
        """Run RICO and ARM-CU test cases."""
        print(f"### Execution of commit {self.commit}")
        input_dir = os.path.join(self.lmdzdir, '1D', 'INPUT', 'PHYS')

        with open(os.path.join(input_dir, 'physiq.def_6A'), encoding='utf-8') as f:
            phys_def_6a = f.read()
        with open(os.path.join(input_dir, 'physiq.def_PHYLMD'), 'w', encoding='utf-8') as f:
            f.write('iflag_physiq=1\n' + phys_def_6a)
        with open(os.path.join(input_dir, 'physiq.def_PHYEX'), 'w', encoding='utf-8') as f:
            f.write('iflag_physiq=2\n' + phys_def_6a)

        for t in self.tests:
            # list_phys = ('PHYEX', 'PHYLMD')
            list_phys = ('PHYEX', )  # no need to run systematically the original version
            for phys in list_phys:
                d = os.path.join(self.lmdzdir, '1D', 'EXEC', f'{phys}L{self.L}', t)
                if self.onlyIfNeeded and os.path.isfile(os.path.join(d, RESULT_FILE)):
                    continue
                os.makedirs(d, exist_ok=True)

                oldcases = os.path.join(self.lmdzdir, '1D', 'OLDCASES', t)
                for item in os.listdir(oldcases):
                    src = os.path.join(oldcases, item)
                    dst = os.path.join(d, item)
                    self._symlink(src, dst)
                for item in os.listdir(os.path.join(self.lmdzdir, '1D', 'INPUT', 'DEF')):
                    src = os.path.join(self.lmdzdir, '1D', 'INPUT', 'DEF', item)
                    dst = os.path.join(d, item)
                    if os.path.isfile(src) and not os.path.lexists(dst):
                        os.symlink(src, dst)

                shutil.copy2(os.path.join(self.lmdzdir, '1D', 'INPUT', 'PHYS',
                                          f'physiq.def_{phys}'), os.path.join(d, 'physiq.def'))

                if self.rad == 'oldrad':
                    run_command(
                        ['sed', '-i', '-e', 's/iflag_rrtm=.*$/iflag_rrtm=0/',
                         '-e', 's/NSW=.*$/NSW=2/', 'physiq.def'],
                        cwd=d, check=False)

                if self.rad == 'ecrad':
                    shutil.copy2(os.path.join(self.lmdzdir, 'modipsl', 'modeles', 'LMDZ',
                                              'DefLists', 'namelist_ecrad'), d)
                    data_dir = os.path.join(self.lmdzdir, 'modipsl', 'modeles', 'LMDZ',
                                            'libf', 'phylmd', 'ecrad', 'data')
                    if os.path.isdir(data_dir):
                        shutil.copytree(data_dir, os.path.join(d, 'data'),
                                        dirs_exist_ok=True, symlinks=True)
                    run_command(
                        ['sed', '-i', '-e', 's@iflag_rrtm=1@iflag_rrtm=2@', 'physiq.def'],
                        cwd=d)

                vert_dir = os.path.join(self.lmdzdir, '1D', 'INPUT', 'VERT', f'L{self.L}')
                for item in os.listdir(vert_dir):
                    src = os.path.join(vert_dir, item)
                    dst = os.path.join(d, item)
                    if os.path.isfile(src) and not os.path.lexists(dst):
                        os.symlink(src, dst)

                self._symlink(f'L{self.L}.def', os.path.join(d, 'vert.def'))

                for ext in ('.dat', '.data', '.def'):
                    for f in os.listdir(oldcases):
                        if f.endswith(ext):
                            dst = os.path.join(d, f)
                            if os.path.isfile(dst) or os.path.islink(dst):
                                os.unlink(dst)
                            shutil.copy2(os.path.join(oldcases, f), d)

                compile_script = os.path.join(d, 'compile.sh')
                with open(compile_script, 'w', encoding='utf-8') as fh:
                    fh.write(f"cd {self.lmdzdir}/1D/bin\n{self.compilecmd}\n")
                os.chmod(compile_script, 0o755)

                exec_name = self._executable()
                if exec_name is None:
                    raise CheckCommitError(
                        "LMDZ executable not found (" + ', '.join(self._executables()) + ")",
                        12)
                self._symlink(exec_name, os.path.join(d, 'lmdz1d.e'))

                if phys == 'PHYEX':
                    # day_step=144 replaced by day_step=1440 ('$': end of line, re.M)
                    gcm_file = Path(d, 'gcm1d.def')
                    if gcm_file.is_file():
                        gcm_file.write_text(re.sub(r'day_step=144$', 'day_step=1440',
                                                   gcm_file.read_text(encoding='utf-8'),
                                                   flags=re.M),
                                            encoding='utf-8')

                with timed(self.perffile, self.name, 'lmdz', t):
                    run_command(['./lmdz1d.e'], cwd=d,
                                out_path=os.path.join(d, 'execution.log'),
                                display='never', check=False)

    def _exec_dir(self, test, packname=None, phys='PHYEX'):
        """Execution directory of a test case (for the pack *packname*, default: this commit)"""
        return os.path.join(self.LMDZPACK, packname or self.name, 'LMDZ', '1D', 'EXEC',
                            f'{phys}L{self.L}', test)

    def comparison(self):
        """Compare the results (phys.nc files) against the reference commit."""
        print(f"### Check commit {self.commit} against commit {self.reference}")
        refByTest = self.resolve_ref_per_test(self.json_content)

        # Result files, missing references collected by reference commit
        test_info = {}
        missing_by_ref = {}
        for t in self.tests:
            if t not in self.allowedTests:
                continue
            caseref = refByTest.get(t, '')
            file1 = os.path.join(self._exec_dir(t), RESULT_FILE)
            file2 = os.path.join(self._exec_dir(t, escape_commit(caseref)), RESULT_FILE) \
                if caseref else None
            test_info[t] = dict(file1=file1, file2=file2, caseref=caseref)
            if caseref and not os.path.isfile(file2):
                missing_by_ref.setdefault(caseref, []).append(t)

        # Computation of the missing references (one call per reference commit)
        if self.computeRefIfNeeded:
            for caseref, tests_list in missing_by_ref.items():
                run_command(
                    [sys.executable, '-m', 'pyphyextools.testing.check_lmdz',
                     '-p', '-c', '-r', '-t', ','.join(tests_list),
                     '--onlyIfNeeded', caseref])

        alltests = 0
        message = ""
        for t, info in test_info.items():
            mess = []
            if not info['caseref']:
                mess.append(f"No reference for case {t}")
            if not os.path.isfile(info['file1']):
                mess.append(f"Result ({info['file1']}) for commit {self.commit} does not "
                            "exist, please run the simulation")
            if info['caseref'] and not os.path.isfile(info['file2']):
                mess.append(f"Result ({info['file2']}) for commit {info['caseref']} "
                            "does not exist, please run the simulation")
            if mess:
                message += ' ' + ' and '.join(mess) + '\n'
                alltests += 1
            else:
                print(f"Comparison for case {t}...")
                if comp_lmdz(info['file1'], info['file2']) != 0:
                    message += f" Results differ for case {t}\n"
                    alltests += 1

        if alltests == 0:
            print("SUCCESS, files are identical")
            return 0
        print("*************** Files are different *******************")
        print(message)
        return 50

    def cleaning(self):
        """Remove the LMDZ pack directory."""
        packdir = os.path.join(self.LMDZPACK, self.name)
        print(f"### Remove model directory for commit {self.commit}")
        if os.path.isdir(packdir):
            shutil.rmtree(packdir)


def main():
    """Entry point for the ``phyex-check_lmdz`` command."""
    run_tool(CheckCommitLmdz, module_name='pyphyextools.testing.check_lmdz')


if __name__ == '__main__':
    main()
