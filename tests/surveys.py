"""Small synthetic survey files. Same bytes every time, so results are repeatable."""

import io

import numpy as np

BBOX = {'westBoundLongitude': -122.40, 'eastBoundLongitude': -122.39,
        'southBoundLatitude': 37.80, 'northBoundLatitude': 37.81}


def cloud(nx, ny, spacing, x0=0., y0=0., seed=0):
    """Jittered grid with a pier-shaped notch, so the outline is concave."""
    rng = np.random.default_rng(seed)
    gx, gy = np.meshgrid(np.arange(nx) * spacing, np.arange(ny) * spacing)
    x = gx.ravel() + rng.normal(0, spacing * .03, nx * ny)
    y = gy.ravel() + rng.normal(0, spacing * .03, nx * ny)
    notch = (abs(x - nx * spacing * .6) < nx * spacing * .12) & (y > ny * spacing * .4)
    x, y = x[~notch], y[~notch]
    depth = 30 + 8 * np.sin(x / spacing / 8) + 4 * np.cos(y / spacing / 6)
    return np.column_stack([x + x0, y + y0, depth])


def _noaa_rows():
    p = cloud(20, 20, 1e-4)
    return np.column_stack([37.8 + p[:, 1], -122.4 + p[:, 0], p[:, 2]])


def _grid():
    z = -(20 + 5 * np.sin(np.arange(30) / 7)[:, None] + 3 * np.cos(np.arange(25) / 5)[None])
    return z.astype('f4')


def feet_xyz(path):
    np.savetxt(path, cloud(30, 40, 15, 6e6, 2.1e6), fmt='%.3f')


def neighbour_xyz(path):
    np.savetxt(path, cloud(30, 30, 7, 6e6 + 380, 2.1e6 + 100, seed=1), fmt='%.3f')


def distant_xyz(path):
    np.savetxt(path, cloud(20, 20, 15, 7e6, 2.1e6), fmt='%.3f')


def dense_xyz(path):
    np.savetxt(path, cloud(230, 230, 1, 6e6, 2.1e6), fmt='%.3f', delimiter='\t')


def utm_csv(path):
    """Metric, negative depths, header, a 4th column and one bad row."""
    p = cloud(30, 30, 2, 5.5e5, 4.1e6)
    p[:, 2] *= -1
    np.savetxt(path, np.column_stack([p, np.ones(len(p))]), fmt='%.3f',
               delimiter=',', header='E,N,Z,unc', comments='')
    with open(path, 'a') as f:
        f.write('bad,,\n')


def noaa_txt(path):
    np.savetxt(path, _noaa_rows(), fmt='%.7f', delimiter=',')


def noaa_pdf(path):
    from pypdf import PdfWriter
    text = io.StringIO()
    np.savetxt(text, _noaa_rows(), fmt='%.7f', delimiter=',')
    w = PdfWriter()
    w.add_blank_page(99, 99)
    w.add_attachment('H12345_Depths.txt', text.getvalue().encode())
    w.write(path)


def bag(path):
    import h5py
    xml = '<a>' + ''.join(f'<{t}><Decimal>{v}</Decimal></{t}>' for t, v in BBOX.items()) + '</a>'
    z = _grid()
    z[:8, :6] = 1_000_000.0   # BAG nodata
    with h5py.File(path, 'w') as f:
        g = f.create_group('BAG_root')
        g['metadata'] = np.frombuffer(xml.encode(), 'S1')
        g['elevation'] = z


def geotiff(path):
    """Projected (UTM) GeoTIFF with 2 m cells, written with Pillow only."""
    from PIL import Image, TiffImagePlugin
    z = _grid()
    z[:8, :6] = -999999   # CUDEM nodata
    tags = TiffImagePlugin.ImageFileDirectory_v2()
    for tag, value in ((33550, (2., 2., 0.)), (33922, (0., 0., 0., 5e5, 4.1e6, 0.))):
        tags.tagtype[tag] = 12   # double
        tags[tag] = value
    Image.fromarray(z).save(path, tiffinfo=tags)
