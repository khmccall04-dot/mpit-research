"""Write complete, uniquely named run directories without replacing earlier runs."""

from datetime import datetime
from hashlib import file_digest
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np


def file_sha256(path):
    with Path(path).open('rb') as file:
        return file_digest(file, 'sha256').hexdigest()


def save_array_run(root, arrays_name, arrays, report, *, checksum_key='data_sha256'):
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    stamp = datetime.fromisoformat(report['timestamp_utc']).strftime('%Y%m%dT%H%M%S_%fZ')
    with TemporaryDirectory(dir=root, prefix='.pending-') as pending:
        work = Path(pending)
        staging = work / 'result'
        staging.mkdir()
        destination = root / f"{stamp}_{work.name.removeprefix('.pending-')}"
        arrays_file = staging / arrays_name
        np.savez_compressed(arrays_file, **arrays)
        report[checksum_key] = file_sha256(arrays_file)
        (staging / 'manifest.json').write_text(json.dumps(report, indent=2, allow_nan=False) + '\n', encoding='utf-8')
        staging.rename(destination)
    return destination, report
