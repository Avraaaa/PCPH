# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy", "scikit-learn", "pillow"]
# ///
"""Machine-learning point clouds for the benchmark's --ml tier.

Usage: uv run bench/ml.py [--quantiles]
Downloads once into out/ml (gitignored, through scikit-learn's fetch_openml cache) and writes each cloud, one point
per line, to out/bench/ml/<name>.txt. Every subsample uses a fixed seed. Then prints, for each cloud, low quantiles
of its pairwise distances (from 400,000 random pairs), from which bench/run.py's ML rows take their thresholds.

Datasets, sources and terms (none is redistributed here):
- digits: scikit-learn's bundled copy of the UCI optical recognition of handwritten digits (Alpaydin and Kaynak,
  1998; CC BY 4.0), 1,797 images of 8 x 8 grey levels 0 to 16, as points in R^64.
- mnist: MNIST (LeCun, Cortes and Burges), OpenML 554 `mnist_784`, 70,000 images of 28 x 28, pixels scaled to
  [0, 1], as points in R^784; random subsamples, single classes, and PCA projections (fitted on the subsample).
- fashion: Fashion-MNIST (Xiao, Rasul and Vollgraf, 2017; MIT licence), OpenML 40996, the same layout.
- cifar: CIFAR-10 (Krizhevsky, 2009), OpenML 40927 `CIFAR_10`, 60,000 colour images of 32 x 32 x 3 scaled to [0, 1],
  as points in R^3072; skipped if the download fails.
- activations: after Naitzat, Zhitnikov and Lim, "Topology of deep neural networks" (JMLR 2020): an MLP with hidden
  layers 256, 128 and 64 (ReLU, scikit-learn, random_state 0) trained on 20,000 MNIST training images; the hidden
  activations per layer of 2,000 sevens among the 40,000 training images it never saw, and the last layer's
  activations of the 10,000 MNIST test images (the last 10,000 of the 70,000).
- patches: natural image patches after Lee, Pedersen and Mumford (2003) and Carlsson, Ishkhanov, de Silva and
  Zomorodian (2008): 3 x 3 patches of scikit-learn's two sample images (china.jpg by danielbuechele and flower.jpg
  by vultilion, Flickr, CC BY 2.0, per sklearn/datasets/images/README.txt), grey, log intensity, the top 20% by D-norm contrast, mean-centred and divided by their D-norm, in the
  8-dimensional eigenbasis of D (the DCT basis up to rotations within eigenspaces, so with the same distances): points
  on S^7; of 50,000 random ones, the 5,000 densest by the distance to their 15th nearest neighbour.
"""
import os, sys
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CACHE = os.path.join(ROOT, 'out', 'ml')
TARGET = os.path.join(ROOT, 'out', 'bench', 'ml')


def save(name, points):
    os.makedirs(TARGET, exist_ok=True)
    path = os.path.join(TARGET, name + '.txt')
    # written whole before it takes the name, so an interrupted run leaves no partial cloud behind
    part = f'{path}.{os.getpid()}.part'
    np.savetxt(part, np.asarray(points, dtype=np.float64), fmt='%.7g')
    os.replace(part, path)
    print(f'{name}: {len(points)} points in R^{points.shape[1]}', flush=True)
    return path


def sample(rng, count, size):
    return np.sort(rng.choice(count, size=size, replace=False))


def pca(points, components):
    from sklearn.decomposition import PCA
    return PCA(n_components=components, random_state=0).fit_transform(points)


def openml(name, version=None):
    from sklearn.datasets import fetch_openml
    data = fetch_openml(name, version=version, data_home=CACHE, as_frame=False, parser='liac-arff')
    return data.data.astype(np.float64), data.target


def digits():
    from sklearn.datasets import load_digits
    points = load_digits().data.astype(np.float64)
    save('digits1797', points)
    save('digits300', points[sample(np.random.default_rng(1), len(points), 300)])


def mnist():
    points, labels = openml('mnist_784', 1)
    points /= 255.0
    rng = np.random.default_rng(2)
    train = points[:60000]
    for size in (1000, 5000, 10000):
        chosen = train[sample(rng, 60000, size)]
        save(f'mnist{size}', chosen)
    save('mnist10000_pca50', pca(chosen, 50))
    for digit in ('1', '8'):
        rows = np.flatnonzero(labels[:60000] == digit)
        save(f'mnist{digit}_2000', train[np.sort(rng.choice(rows, size=2000, replace=False))])
    save('mnist2000_pca50', pca(train[sample(rng, 60000, 2000)], 50))
    return points, labels


def fashion():
    points, labels = openml('Fashion-MNIST', 1)
    points /= 255.0
    rng = np.random.default_rng(3)
    save('fashion5000', points[sample(rng, len(points), 5000)])
    save('fashion2000_pca50', pca(points[sample(rng, len(points), 2000)], 50))


def cifar():
    points, labels = openml('CIFAR_10', 1)
    points /= 255.0
    rng = np.random.default_rng(4)
    save('cifar2000', points[sample(rng, len(points), 2000)])
    save('cifar5000_pca100', pca(points[sample(rng, len(points), 5000)], 100))


def activations(points, labels):
    from sklearn.neural_network import MLPClassifier
    rng = np.random.default_rng(5)
    rows = sample(rng, 60000, 20000)
    model = MLPClassifier(hidden_layer_sizes=(256, 128, 64), random_state=0, max_iter=30)
    model.fit(points[rows], labels[rows])
    test, tested = points[60000:], labels[60000:]
    print(f'mlp test accuracy {model.score(test, tested):.4f}', flush=True)

    def layers(batch):
        found, current = [], batch
        for weights, bias in zip(model.coefs_[:-1], model.intercepts_[:-1]):
            current = np.maximum(current @ weights + bias, 0.0)
            found.append(current)
        return found

    # one class, as a manifold the network folds layer by layer (Naitzat et al.): sevens from the 40,000 training
    # images the network never saw, as the test set holds only 1,028
    unseen = np.setdiff1d(np.arange(60000), rows)
    sevens = unseen[labels[unseen] == '7']
    chosen = points[np.sort(rng.choice(sevens, size=2000, replace=False))]
    for width, layer in zip((256, 128, 64), layers(chosen)):
        save(f'act7_2000_l{width}', layer)
    mixed = layers(test)[-1]
    save('act10000_l64', mixed)


def patches():
    from sklearn.datasets import load_sample_images
    rng = np.random.default_rng(6)
    # D: the sum of (x_i - x_j)^2 over the 12 pairs of 4-adjacent pixels of a 3 x 3 patch
    D = np.zeros((9, 9))
    for r in range(3):
        for c in range(3):
            for dr, dc in ((0, 1), (1, 0)):
                if r + dr < 3 and c + dc < 3:
                    i, j = 3 * r + c, 3 * (r + dr) + c + dc
                    D[i, i] += 1
                    D[j, j] += 1
                    D[i, j] -= 1
                    D[j, i] -= 1
    values, vectors = np.linalg.eigh(D)
    basis = vectors[:, 1:] * np.sqrt(values[1:])
    collected = []
    for image in load_sample_images().images:
        grey = np.log1p(image.astype(np.float64) @ np.array([0.299, 0.587, 0.114]))
        h, w = grey.shape
        windows = np.lib.stride_tricks.sliding_window_view(grey, (3, 3)).reshape(-1, 9)
        collected.append(windows)
    windows = np.concatenate(collected)
    centred = windows - windows.mean(axis=1, keepdims=True)
    contrast = np.sqrt(np.einsum('ij,jk,ik->i', centred, D, centred))
    keep = contrast >= np.quantile(contrast, 0.8)
    unit = centred[keep] / contrast[keep, None]
    points = unit @ basis
    points = points[rng.choice(len(points), size=50000, replace=False)]
    from sklearn.neighbors import NearestNeighbors
    distances, _ = NearestNeighbors(n_neighbors=16).fit(points).kneighbors(points)
    densest = np.sort(np.argsort(distances[:, 15], kind='stable')[:5000])
    save('patches5000', points[densest])


def quantiles():
    # only the clouds (bench/run.py caches .enclosing files beside them), each with its own seed
    for name in sorted(f for f in os.listdir(TARGET) if f.endswith('.txt')):
        rng = np.random.default_rng(7)
        points = np.loadtxt(os.path.join(TARGET, name))
        a = rng.integers(0, len(points), 400000)
        b = rng.integers(0, len(points), 400000)
        keep = a != b
        a, b = a[keep], b[keep]
        # in chunks, as 400,000 differences in R^3072 would take 10 GB
        lengths = np.concatenate([np.linalg.norm(points[a[k:k + 10000]] - points[b[k:k + 10000]], axis=1)
                                  for k in range(0, len(a), 10000)])
        q = np.quantile(lengths, [0.01, 0.02, 0.05, 0.1, 0.2, 0.5])
        print(f'{name[:-4]:22} n={len(points):6} d={points.shape[1]:5} quantiles 1% 2% 5% 10% 20% 50%: '
              + ' '.join(f'{x:.4g}' for x in q), flush=True)


def main():
    if '--quantiles' in sys.argv:
        return quantiles()
    os.makedirs(CACHE, exist_ok=True)
    digits()
    points, labels = mnist()
    activations(points, labels)
    fashion()
    patches()
    try:
        cifar()
    except Exception as error:
        print(f'cifar skipped: {error}', flush=True)
    quantiles()


if __name__ == '__main__':
    sys.exit(main())
