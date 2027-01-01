"""Verify distributed files, relative to this program. No downloads."""
import csv
import hashlib
from pathlib import Path

base = Path(__file__).resolve().parent


def verify(target, expected):
    if target.is_symlink() or not target.is_file():
        raise ValueError(f'Missing file or link: {target.name}')
    with target.open('rb') as stream:
        if hashlib.file_digest(stream,'sha256').hexdigest() != expected:
            raise ValueError(f'Checksum mismatch for {target.name}')


if __name__=='__main__':
    lines = (base/'SHA256SUMS').read_text().splitlines()
    for line in lines:
        digest,filename = line.split('  ',1)
        if not (base/filename).resolve().is_relative_to(base):
            raise ValueError('Unexpected file path')
        verify(base/filename,digest)
    with (base/'upstream/source_modules.tsv').open() as file:
        modules = list(csv.DictReader(file,delimiter='\t'))
    for row in modules:
        verify(base/'upstream/project_template'/row['file'],row['candidate_sha256'])
    print(f'PASS: {len(lines)} files, including {len(modules)} archived modules.')
