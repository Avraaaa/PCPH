# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy"]
# ///
"""Real point clouds for the benchmark: the Stanford 3D Scanning Repository's bunny, dragon and armadillo, and
the point clouds of Otter et al.'s benchmark (A roadmap for the computation of persistent homology, 2017).

Usage: uv run bench/real.py
Downloads the archives once into out/real (gitignored) and writes each scan's vertices, as x y z lines,
to out/bench/real/<name><points>.txt. Terms: research use, with credit to the Stanford Computer Graphics
Laboratory (https://graphics.stanford.edu/data/3Dscanrep/); the files are not redistributed here.
Exact duplicate vertices are kept: they are part of the data (the full dragon has 2,100).
Otter et al.'s files (https://github.com/n-otter/PH-roadmap, data_sets/roadmap_datasets_point_cloud) are
copied as they are to out/bench/real/otter_<name>.txt.
"""
import gzip, os, tarfile, urllib.request
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOWNLOADS = os.path.join(ROOT, 'out', 'real')
TARGET = os.path.join(ROOT, 'out', 'bench', 'real')
SITE = 'https://graphics.stanford.edu/pub/3Dscanrep/'
# archive, member inside it (None for a plain gzip), output name
SCANS = [('bunny.tar.gz', 'bunny/reconstruction/bun_zipper.ply', 'bunny'),
         ('bunny.tar.gz', 'bunny/reconstruction/bun_zipper_res2.ply', 'bunny'),
         ('dragon/dragon_recon.tar.gz', 'dragon_recon/dragon_vrip.ply', 'dragon'),
         ('dragon/dragon_recon.tar.gz', 'dragon_recon/dragon_vrip_res2.ply', 'dragon'),
         ('dragon/dragon_recon.tar.gz', 'dragon_recon/dragon_vrip_res3.ply', 'dragon'),
         ('armadillo/Armadillo.ply.gz', None, 'armadillo')]


OTTER = 'https://raw.githubusercontent.com/n-otter/PH-roadmap/master/data_sets/roadmap_datasets_point_cloud/'
OTTER_FILES = {'dragon2000': 'dragon_vrip.ply.txt_2000_.txt',
               'klein900': 'klein_bottle_pointcloud_new_900.txt',
               'celegans': 'celegans_weighted_undirected_reindexed_for_matlab.txt_maxdist_2.6429_SP_distmat.txt_'
                           'point_cloud.txt',
               'fractal': 'fractal_9_5_2_random_edge_list.txt_0.19795_point_cloud.txt',
               'house': 'house104_edge_list.txt_0.72344_point_cloud.txt',
               'senate': 'senate104_edge_list.txt_0.68902_point_cloud.txt',
               'network': 'network379_edge_list.txt_38.3873_point_cloud.txt',
               'hiv': 'HIV1_2011.all.nt.concat.fa_hdm.txt_point_cloud.txt',
               'genome': 'human_gene2_sampled_reindexed_for_matlab.txt_maxdist_91.9097_SP_distmat.txt_point_cloud.txt'}


def fetch(archive):
    path = os.path.join(DOWNLOADS, os.path.basename(archive))
    if not os.path.exists(path):
        os.makedirs(DOWNLOADS, exist_ok=True)
        print('downloading', SITE + archive, flush=True)
        urllib.request.urlretrieve(SITE + archive, path + '.part')
        os.replace(path + '.part', path)
    return path


def read(archive, member):
    path = fetch(archive)
    if member is None:
        with gzip.open(path) as file:
            return file.read()
    with tarfile.open(path) as tar:
        return tar.extractfile(member).read()


def vertices(data):
    # the header names the vertex count and properties; the scans are ascii, or binary big-endian with x y z first
    end = data.index(b'\n', data.index(b'end_header')) + 1
    header = data[:end].decode('ascii', 'replace').replace('\r', '').split('\n')
    count = next(int(line.split()[2]) for line in header if line.startswith('element vertex'))
    properties = []
    reading = False
    for line in header:
        if line.startswith('element'):
            reading = line.startswith('element vertex')
        elif reading and line.startswith('property'):
            properties.append(line.split()[1])
    if 'ascii' in header[1]:
        rows = data[end:].decode('ascii').split('\n')[:count]
        return np.array([[float(v) for v in row.split()[:3]] for row in rows])
    sizes = {'float': 'f4', 'float32': 'f4', 'double': 'f8', 'uchar': 'u1', 'int': 'i4'}
    dtype = np.dtype([(f'p{i}', '>' + sizes[p]) for i, p in enumerate(properties)])
    table = np.frombuffer(data, dtype=dtype, count=count, offset=end)
    return np.stack([table['p0'], table['p1'], table['p2']], axis=1).astype(np.float64)


os.makedirs(TARGET, exist_ok=True)
for archive, member, name in SCANS:
    points = vertices(read(archive, member))
    target = os.path.join(TARGET, f'{name}{len(points)}.txt')
    if not os.path.exists(target):
        # nine significant digits hold a float32 exactly; written aside first, so an interrupted run leaves no
        # truncated file that the next would skip
        part = f'{target}.{os.getpid()}.part'
        np.savetxt(part, points, fmt='%.9g', newline='\n')
        os.replace(part, target)
    print(target, len(points), 'points,', len(np.unique(points, axis=0)), 'distinct')
for name, file in OTTER_FILES.items():
    target = os.path.join(TARGET, f'otter_{name}.txt')
    if not os.path.exists(target):
        print('downloading', OTTER + file, flush=True)
        urllib.request.urlretrieve(OTTER + file, target + '.part')
        os.replace(target + '.part', target)
    print(target, len(np.loadtxt(target, ndmin=2)), 'points')
