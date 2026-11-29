"""Execute the combined report's verification notebooks using a SageMath kernel."""
import argparse
from pathlib import Path

import nbformat
from nbclient import NotebookClient
from jupyter_client.kernelspec import KernelSpecManager


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--kernel', help='registered SageMath kernel name')
    parser.add_argument('--root', type=Path, default=Path.cwd(),
                        help='project root containing the computations directory')
    args = parser.parse_args()
    specs = KernelSpecManager().get_all_specs()
    candidates = [name for name, spec in specs.items()
                  if 'sage' in spec['spec']['display_name'].lower()]
    sage_language = [name for name in candidates
                     if specs[name]['spec']['language'].lower() == 'sage']
    kernel = args.kernel or next(iter(sorted(sage_language or candidates)), None)
    if kernel is None:
        parser.error('no registered SageMath kernel; register one or pass --kernel')
    root = args.root.resolve()
    for name in ('circular_saturation.ipynb', 'path_coefficients.ipynb', 'path_inequalities.ipynb'):
        path = root / 'computations' / name
        notebook = nbformat.read(path, as_version=4)
        NotebookClient(notebook, timeout=180, kernel_name=kernel,
                       resources={'metadata': {'path': str(root)}}).execute()
        nbformat.write(notebook, path)
        print(f'{name}: executed successfully with {kernel}', flush=True)


if __name__ == '__main__':
    main()
