"""Setup script for YESCAPE that automatically initializes Git submodules in `external/`."""
from pathlib import Path
import subprocess
from setuptools import setup
from setuptools.command.develop import develop
from setuptools.command.install import install


def _init_submodules():
    repo_root = Path(__file__).resolve().parent
    if (repo_root / '.git').exists() and (repo_root / '.gitmodules').exists():
        try:
            subprocess.run(
                ['git', 'submodule', 'update', '--init', '--recursive'],
                cwd=repo_root,
                check=False,
            )
        except Exception:
            pass


class CustomInstall(install):
    def run(self):
        _init_submodules()
        super().run()


class CustomDevelop(develop):
    def run(self):
        _init_submodules()
        super().run()


if __name__ == '__main__':
    setup(cmdclass={'install': CustomInstall, 'develop': CustomDevelop})
