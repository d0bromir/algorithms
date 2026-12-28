#!/usr/bin/env python3
# Folio sizes of a file's page cache. Maps the file, picks sampled 2 MiB regions
# that are fully cached (mincore), touches their pages (no disk reads: only
# cached regions), reads each page's frame number (/proc/self/pagemap) and flags
# (/proc/kpageflags), and counts folios from the compound head and tail flags.
# Needs root (frame numbers).   page_cache_folios.py FILE [REGIONS]
import collections, ctypes, ctypes.util, os, random, struct, sys

path = sys.argv[1]
want = int(sys.argv[2]) if len(sys.argv) > 2 else 300
libc = ctypes.CDLL(ctypes.util.find_library('c'), use_errno=True)
libc.mmap.restype = ctypes.c_void_p
libc.mmap.argtypes = [ctypes.c_void_p, ctypes.c_size_t, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_long]
libc.mincore.argtypes = [ctypes.c_void_p, ctypes.c_size_t, ctypes.c_char_p]
PAGE = os.sysconf('SC_PAGE_SIZE')
REG = (2 << 20) // PAGE
HEAD, TAIL = 1 << 15, 1 << 16

fd = os.open(path, os.O_RDONLY)
size = os.fstat(fd).st_size
nreg = size // (REG * PAGE)
length = nreg * REG * PAGE
addr = libc.mmap(None, length, 1, 1, fd, 0)  # PROT_READ, MAP_SHARED
if addr is None or addr == ctypes.c_void_p(-1).value:
    sys.exit('mmap failed: errno %d' % ctypes.get_errno())
vec = ctypes.create_string_buffer(length // PAGE)
if libc.mincore(addr, length, vec) != 0:
    sys.exit('mincore failed: errno %d' % ctypes.get_errno())
res = vec.raw
cached = sum(b & 1 for b in res)
full = [r for r in range(nreg) if all(b & 1 for b in res[r * REG:(r + 1) * REG])]
random.seed(1)
pick = random.sample(full, min(want, len(full)))
pm = os.open('/proc/self/pagemap', os.O_RDONLY)
kf = os.open('/proc/kpageflags', os.O_RDONLY)
folio = collections.Counter()  # pages, by the size of the folio holding them
for r in pick:
    base = addr + r * REG * PAGE
    for i in range(REG):
        ctypes.c_char.from_address(base + i * PAGE).value
    ent = os.pread(pm, 8 * REG, (base // PAGE) * 8)
    pfn, flags = [], []
    for i in range(REG):
        e, = struct.unpack_from('<Q', ent, 8 * i)
        p = e & ((1 << 55) - 1) if e >> 63 else None
        pfn.append(p)
        flags.append(struct.unpack('<Q', os.pread(kf, 8, p * 8))[0] if p else None)
    i = 0
    while i < REG:  # folios that start in the region; a region's leading tails are skipped
        f = flags[i]
        if f is None:
            folio['unmapped'] += 1; i += 1; continue
        if f & TAIL:
            i += 1; continue
        n = 1
        if f & HEAD:
            while i + n < REG and flags[i + n] is not None and flags[i + n] & TAIL and pfn[i + n] == pfn[i] + n:
                n += 1
        folio[n] += n
        i += n
tot = sum(v for k, v in folio.items() if k != 'unmapped')
print('%s: %.2f GB, %.1f %% cached, %d of %d 2-MiB regions fully cached, %d sampled' % (
    path, size / 1e9, 100.0 * cached / max(1, len(res)), len(full), nreg, len(pick)))
print('  pages by folio size (pages: share): ' + ', '.join(
    '%s: %.1f %%' % (k, 100.0 * v / max(1, tot)) for k, v in sorted(
        ((k, v) for k, v in folio.items() if k != 'unmapped'))))
if folio['unmapped']:
    print('  unmapped after touch: %d pages' % folio['unmapped'])
