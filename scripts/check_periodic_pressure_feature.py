#!/usr/bin/env python3
"""Check FFT dependency is excluded from the default 3D feature graph."""
import subprocess


def tree(extra):
    return subprocess.check_output(['cargo','tree','--locked','-p','hemo-solver-3d','--no-default-features',*extra],text=True)


def main():
    default=tree([]);enabled=tree(['--features','spectral-pressure'])
    absent='rustfft v' not in default;present='rustfft v6.4.1' in enabled
    print('default FFT absent:',absent,'enabled pinned FFT present:',present)
    return 0 if absent and present else 1


if __name__=='__main__':raise SystemExit(main())
