"""Read a remote ZIP through validated, optionally cached HTTP byte ranges."""

import io
from pathlib import Path
from tempfile import NamedTemporaryFile
from time import sleep
from urllib.error import URLError
from urllib.request import Request, urlopen


class Remote(io.RawIOBase):
    def __init__(self, url, size, *, cache_dir=None, block_size=64 * 1024):
        self.url = url
        self.size = size
        self.cache_dir = cache_dir
        self.block_size = block_size
        self.position = 0
        self.block_start = -1
        self.block = b""
        if cache_dir is not None:
            cache_dir.mkdir(parents=True, exist_ok=True)

    def seekable(self):
        return True

    def readable(self):
        return True

    def tell(self):
        return self.position

    def seek(self, offset, whence=io.SEEK_SET):
        if whence == io.SEEK_CUR:
            offset += self.position
        elif whence == io.SEEK_END:
            offset += self.size
        elif whence != io.SEEK_SET:
            raise ValueError(f"Invalid seek mode: {whence}")
        if offset < 0:
            raise ValueError(f"Negative seek: {offset}")
        self.position = offset
        return offset

    def _get_block(self, start):
        end = min(start + self.block_size, self.size) - 1
        cache_path = self.cache_dir / f"{start}-{end}.bin" if self.cache_dir else None
        if cache_path is not None and cache_path.is_file():
            cached = cache_path.read_bytes()
            if len(cached) == end - start + 1:
                return cached

        request = Request(
            self.url,
            headers={"Range": f"bytes={start}-{end}", "Accept-Encoding": "identity"},
        )
        for attempt in range(3):
            try:
                with urlopen(request, timeout=45) as response:
                    expected_range = f"bytes {start}-{end}/{self.size}"
                    if response.status != 206 or response.headers.get("Content-Range") != expected_range:
                        raise ValueError(f"Expected partial response for {expected_range}")
                    data = response.read()
                if len(data) != end - start + 1:
                    raise OSError(f"Incomplete transfer for {expected_range}")
                break
            except (URLError, OSError):
                if attempt == 2:
                    raise
                sleep(2 ** attempt)

        if cache_path is not None:
            with NamedTemporaryFile(dir=cache_path.parent, delete=False) as output:
                temporary_path = Path(output.name)
                try:
                    output.write(data)
                except BaseException:
                    output.close()
                    temporary_path.unlink(missing_ok=True)
                    raise
            try:
                temporary_path.replace(cache_path)
            finally:
                temporary_path.unlink(missing_ok=True)
        return data

    def read(self, count=-1):
        remaining = max(0, self.size - self.position)
        count = remaining if count < 0 else min(count, remaining)
        result = bytearray()
        while count:
            if not self.block_start <= self.position < self.block_start + len(self.block):
                start = self.position // self.block_size * self.block_size
                self.block = self._get_block(start)
                self.block_start = start
            offset = self.position - self.block_start
            part = self.block[offset : offset + count]
            result.extend(part)
            self.position += len(part)
            count -= len(part)
        return bytes(result)
