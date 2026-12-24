"""Rebuild the primary charge windows from the frozen promotion ledger."""

import csv
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1] / 'data' / 'search'
sys.path.insert(0, str(HERE / 'blind'))
from signals import peaks, save


def read_promotions():
    with (DATA / 'promoted_fits.csv').open(newline='', encoding='utf-8') as stream:
        for row in csv.DictReader(stream):
            record = {key: int(row[key]) for key in ('pop', 'batch', 'id')}
            record['stable'] = False
            if row['status'] == 'complete':
                record.update({key: float(row[key]) for key in ('c12', 'e12', 'dc', 'x', 'y', 'z', 'g')})
                assert record['dc'] == abs(float(row['c10']) - record['c12'])
                record['stable'] = record['e12'] < 1e-6 and record['dc'] < 1e-4 and row['pinned'] == '0'
            assert record['stable'] == bool(int(row['stable']))
            yield record


def main():
    promotions = list(read_promotions())
    windows = list(peaks(promotions))
    with TemporaryDirectory() as directory:
        replay = Path(directory) / 'windows.csv'
        save(replay, windows)
        assert replay.read_bytes() == (DATA / 'windows.csv').read_bytes(), 'Window catalogue changed'
    print(f'{len(promotions)} promotions, {sum(row["stable"] for row in promotions)} qualifying fits, '
          f'{len(windows)} windows. The catalogue matches the saved CSV byte for byte.')


if __name__ == '__main__':
    main()
