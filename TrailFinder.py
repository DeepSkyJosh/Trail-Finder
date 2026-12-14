"""Trail Finder 0.7 preview • DeepSkyJosh
Bug reports: https://github.com/DeepSkyJosh/Trail-Finder/issues
"""
import os
import sys
import json
import hashlib
import re
import tempfile
import urllib.request
import ssl
from collections import defaultdict
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path

IN_SIRIL = bool(os.getenv("MY_PIPE") or os.getenv("MY_SOCKET"))
if IN_SIRIL:
    import sirilpy
    sirilpy.ensure_installed("numpy", "scipy", "astropy", "sgp4", "PyQt6", "certifi")

import certifi
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage
from scipy.spatial import cKDTree
from sgp4.api import Satrec, SatrecArray

CACHE = Path.home() / ".trail-finder" / "catalogs"
REPO = "caelo-works/tle-mirror"


def download(url, limit):
    req = urllib.request.Request(url, headers={"User-Agent": "TrailFinder/0.7"})
    context = ssl.create_default_context()
    context.load_verify_locations(certifi.where())
    with urllib.request.urlopen(req, timeout=45, context=context) as response:
        data = response.read(limit + 1)
    if len(data) > limit:
        raise ValueError("Download exceeds expected catalog size")
    return data


def archive(day):
    CACHE.mkdir(parents=True, exist_ok=True)
    path = CACHE / (day + ".tle")
    legacy = Path.home() / 'Library' / 'Caches' / 'TrailFinder' / path.name
    if sys.platform == 'darwin' and not path.exists() and legacy.is_file() and day < datetime.now(timezone.utc).date().isoformat():
        return legacy
    if path.exists() and (datetime.now(timezone.utc).timestamp() - path.stat().st_mtime < 21600
                          or datetime.fromtimestamp(path.stat().st_mtime, timezone.utc).date().isoformat() > day):
        return path
    url = f"https://api.github.com/repos/{REPO}/commits?path=tle/catalog.tle&until={day}T23:59:59Z&per_page=1"
    items = json.loads(download(url, 1000000))
    if not items or not re.fullmatch("[a-f0-9]{40}", items[0]["sha"]):
        raise ValueError(f"No archived catalog for {day}")
    base = f"https://raw.githubusercontent.com/{REPO}/{items[0]['sha']}/tle/"
    manifest = download(base + "SHA256SUMS", 100000).decode()
    data = download(base + "catalog.tle", 32000000)
    digest = hashlib.sha256(data).hexdigest()
    if not re.search(r"^" + digest + r"\s+\*?catalog\.tle\s*$", manifest, re.M):
        raise ValueError("Catalog checksum failed")
    with tempfile.NamedTemporaryFile(dir=CACHE, delete=False) as tmp:
        tmp.write(data)
    os.replace(tmp.name, path)
    return path


@dataclass
class Frame:
    path: Path
    index: int
    mid: float
    exposure: float
    site: tuple
    target: str
    scale: int
    shape: tuple
    wcs: object
    shift: tuple = (0, 0)
    peaks: object = None
    lines: list = field(default_factory=list)
    matches: list = field(default_factory=list)
    note: str = ""

    def project(self, radec):
        # FITS rows start at the bottom. All preview coordinates start at the top.
        pixels = self.wcs.all_world2pix(radec, 0, quiet=True)
        pixels = (pixels + .5) / self.scale - .5
        pixels[:, 1] = self.shape[0] - 1 - pixels[:, 1]
        return pixels - self.shift


def read_frame(path, index):
    h = fits.getheader(path, 0)
    if h['NAXIS'] not in (2, 3) or h.get('NAXIS3', 1) not in (1, 3):
        raise ValueError("Expected a single mono or RGB FITS image")
    if re.search("flat|dark|bias", h.get('IMAGETYP', ''), re.I):
        raise ValueError("Calibration frame")
    dt = datetime.fromisoformat(h['DATE-OBS'].replace('Z', '+00:00'))
    if dt.tzinfo is None:
        dt = dt.replace(tzinfo=timezone.utc)
    exposure = float(h.get('EXPTIME', h.get('EXPOSURE', 0)))
    if not 0 < exposure <= 3600:
        raise ValueError("Missing or unsupported exposure")
    dims = (h['NAXIS2'], h['NAXIS1'])
    scale = max(1, int(np.ceil(max(dims) / 600)), round(max(dims) / 512))
    site = None
    try:
        site = (float(h['SITELAT']), float(h['SITELONG']), float(h.get('SITEELEV', 0)))
    except (ValueError, TypeError, KeyError):
        pass
    wcs = None
    if 'CRVAL1' in h and ('CD1_1' in h or 'CDELT1' in h):
        try:
            solution = WCS(h, naxis=2, fix=False)
            if solution.has_celestial and solution.wcs.lng == 0:
                wcs = solution
        except Exception:
            pass
    return Frame(path, index, dt.timestamp()+exposure/2, exposure, site,
                 str(h.get('OBJECT', '')), scale, tuple(x//scale for x in dims), wcs)


def preview(f):
    with fits.open(f.path, memmap=False) as hdus:
        data = hdus[0].data
        if data.ndim == 3:
            data = data.mean(axis=0, dtype=np.float32)
        h, w = f.shape
        s = f.scale
        image = data[:h*s, :w*s].reshape(h, s, w, s).mean((1, 3), dtype=np.float32)
        return np.nan_to_num(image[::-1])


def noise(a):
    center = np.median(a)
    return center, max(float(np.median(np.abs(a-center)) * 1.4826), 1e-10)


def stars(image):
    peaks = image == ndimage.maximum_filter(image, 7)
    y, x = np.where(peaks)
    keep = np.argsort(image[y, x])[-160:]
    return np.column_stack((x[keep], y[keep]))


def register(image, reference):
    a, b = stars(image), stars(reference)
    offsets = (b[None,:,:]-a[:,None,:]).reshape(-1, 2)
    offsets = offsets[(abs(offsets) <= 25).all(axis=1)]
    if not len(offsets):
        return None
    shifts, counts = np.unique(offsets, axis=0, return_counts=True)
    best = shifts[counts.argmax()]
    if counts.max() >= 10 and (np.linalg.norm(offsets-best, axis=1)<1.5).sum() >= 24:
        return tuple(map(int, best))


def streaks(diff):
    # Accumulate votes along potential lines, then check continuous ridge contrast.
    mid, sigma = noise(diff)
    y, x = np.where(diff > mid + 3.5*sigma)
    if len(x)<60 or len(x)>10000:
        return []
    votes = []
    for angle in np.arange(0, np.pi, np.pi/360):
        normal = np.array([np.cos(angle), np.sin(angle)])
        dist = x*normal[0]+y*normal[1]
        bins = np.bincount(np.rint(dist).astype(int)+1024, minlength=2048)
        bins = np.convolve(bins, [1,1,1], mode='same')
        votes.append((bins.max(), bins.argmax()-1024, normal))
    found = []
    for count, offset, normal in sorted(votes, key=lambda v:-v[0])[:24]:
        if count < 60:
            break
        along = np.array([-normal[1], normal[0]])
        points = np.column_stack((x,y))
        select = points[np.abs(points@normal-offset)<1.6]
        bins = np.unique(np.floor((select@along)/5))
        for run in np.split(bins, np.where(np.diff(bins)>2)[0]+1):
            if len(run)<13 or len(run)<.90*(np.ptp(run)+1):
                continue
            path = offset*normal + np.arange(run[0]*5, run[-1]*5+5)[:,None]*along
            def sample(distance):
                return ndimage.map_coordinates(diff, (path+distance*normal).T[::-1], order=1)
            ridge = sample(0) - .5*(sample(-4)+sample(4))
            if np.mean(ridge>0)<.65 or np.median(ridge)<sigma:
                continue
            if any(np.max(abs(line@normal-offset))<10 for line in found):
                continue
            found.append(path[[0,-1]])
    unique = []
    for line in sorted(found, key=lambda v: -np.linalg.norm(v[1]-v[0])):
        for other in unique:
            axis = other[1] - other[0]
            t = np.clip((line-other[0]) @ axis / (axis @ axis), 0, 1)
            if np.max(np.linalg.norm(line-other[0]-t[:, None]*axis, axis=1)) < 10:
                break
        else:
            unique.append(line)
    return unique[:4]


def detect(frames, report):
    from functools import lru_cache
    @lru_cache(maxsize=4)
    def image(i):
        return preview(frames[i])
    for i, f in enumerate(frames):
        report(f"Scanning {i+1} / {len(frames)}")
        try:
            current = image(i)
        except Exception as exc:
            f.note = str(exc)
            continue
        neighbors = [j for j in range(max(0,i-6), min(len(frames),i+7)) if j!=i
                     and frames[j].shape==f.shape and frames[j].target==f.target
                     and frames[j].exposure==f.exposure and abs(f.mid-frames[j].mid)<240]
        neighbors.sort(key=lambda j:(frames[j].wcs is None or bool(frames[j].note),abs(i-j)))
        for j in neighbors:
            try:
                ref = image(j)
            except Exception:
                continue
            shift = register(current, ref)
            if shift is None:
                continue
            if f.wcs is None and frames[j].wcs is not None:
                f.wcs = frames[j].wcs
                f.shift = tuple(np.add(shift, frames[j].shift))
                f.note = "Alignment estimated from " + frames[j].path.name
            dx, dy = shift
            diff = current - ndimage.shift(ref, (-dy,-dx), order=0, cval=np.nan)
            diff[~np.isfinite(diff)] = np.nanmedian(diff)
            center, sigma = noise(diff)
            mask = (diff>center+7*sigma) & (diff==ndimage.maximum_filter(diff, footprint=ndimage.generate_binary_structure(2,1)))
            # Boundary maxima lack a full comparison neighborhood.
            mask[[0,-1],:] = False
            mask[:,[0,-1]] = False
            y,x = np.where(mask)
            keep = np.argsort(diff[y,x])[-2500:]
            if len(keep):
                f.peaks = cKDTree(np.column_stack((x[keep],y[keep])))
            f.lines = streaks(diff)
            break
        else:
            f.lines = streaks(current-ndimage.median_filter(current, size=7))
        if f.wcs is None:
            f.note = "Needs plate solving"

def elements(path, midpoint):
    records = {}
    lines = path.read_text(errors='replace').splitlines()
    for i, first in enumerate(lines[:-1]):
        if not first.startswith('1 ') or len(first)<68:
            continue
        second = lines[i+1]
        if not second.startswith('2 ') or first[2:7]!=second[2:7] or first[62]=='H':
            continue
        try:
            sat = Satrec.twoline2rv(first, second)
            age = abs(sat.jdsatepoch+sat.jdsatepochF - midpoint/86400 - 2440587.5)
            if age>7 or sat.no_kozai<=0:
                continue
            name = lines[i-1].strip().removeprefix('0 ') if i else ''
            if not name or name.startswith('2 '):
                name = 'NORAD '+str(sat.satnum)
            if sat.satnum not in records or age<records[sat.satnum][2]:
                records[sat.satnum] = (sat, name, age)
        except (ValueError, OverflowError):
            continue
    return list(records.values())


def positions(sats, time, site, f):
    import erfa
    jd = 2440587.5 + time / 86400
    integer = np.array([np.floor(jd)])
    err, xyz, _ = sats.sgp4(integer, jd-integer)
    lat, lon, height = site
    theta = erfa.gmst82(jd,0) + np.deg2rad(lon)
    observer = erfa.gd2gc(1,theta,np.deg2rad(lat),height)/1000
    vectors = xyz[:,0,:]-observer
    distances = np.linalg.norm(vectors,axis=1)
    # TEME to approximate J2000, with the same mean precession model as the web preview.
    unit = (vectors / distances[:,None]) @ erfa.pmat76(jd,0)
    ra,dec = np.deg2rad(f.wcs.wcs.crval)
    center = [np.cos(ra)*np.cos(dec),np.sin(ra)*np.cos(dec),np.sin(dec)]
    radius = np.linalg.norm(f.wcs.pixel_scale_matrix @ np.array([0.,f.shape[0]*f.scale]))
    near = np.flatnonzero((err[:,0]==0) & ((unit@center)>np.cos(np.deg2rad(min(85,max(10,2*radius))))))
    x,y,z = unit[near].T
    return near, np.rad2deg(np.column_stack((np.arctan2(y,x),np.arcsin(z))))


def tracks(frames, records, site, report):
    slow = [r for r in records if .0035<r[0].no_kozai<.0053]
    if not slow:
        return
    sats = SatrecArray([r[0] for r in slow])
    groups = defaultdict(list)
    for i,f in enumerate(frames):
        if f.peaks is None or f.wcs is None:
            continue
        report(f"Checking slow passes · {i+1} / {len(frames)}")
        ids,sky = positions(sats,f.mid,site,f)
        if not len(ids):
            continue
        for j,p in zip(ids,f.project(sky)):
            if not np.all((p>=0)&(p<np.array(f.shape[::-1]))):
                continue
            distance,k = f.peaks.query(p)
            if distance<6:
                sat,name,age=slow[j]
                groups[sat.satnum,name,f.target].append((i,p,f.peaks.data[k]))
    for (norad,name,target),hits in groups.items():
        segments = [[]]
        for hit in hits:
            if segments[-1]:
                prev = segments[-1][-1][0]
                if hit[0]-prev>3 or frames[hit[0]].mid-frames[prev].mid>100:
                    segments.append([])
            segments[-1].append(hit)
        for segment in segments:
            if len(segment)<5:
                continue
            offsets = np.array([q-p for _,p,q in segment])
            residual = np.linalg.norm(offsets-np.median(offsets,axis=0),axis=1)
            keep = residual<2.6
            good = [hit for hit,ok in zip(segment,keep) if ok]
            if len(good)<5 or len(good)<.55*(good[-1][0]-good[0][0]+1):
                continue
            rms = float(np.sqrt(np.mean(residual[keep]**2)))
            if rms>1.7 or np.linalg.norm(good[0][1]-good[-1][1])<20:
                continue
            for i,p,q in good:
                frames[i].matches.append(dict(name=name,norad=norad,kind='Motion',
                    track=f'{norad}-{good[0][0]}',count=len(good),scatter=round(rms,2),
                    observed=q.tolist(),predicted=p.tolist()))


def long_matches(f, sats, records, site):
    best = defaultdict(dict)
    half = f.exposure/2
    previous = {}
    for seconds in np.linspace(-half,half,max(3,int(np.ceil(f.exposure/2))+1)):
        ids,sky = positions(sats,f.mid+seconds,site,f)
        current = dict(zip(ids,f.project(sky))) if len(ids) else {}
        for j in current.keys() & previous.keys():
            p,q = previous[j],current[j]
            if not np.all(np.isfinite([p,q])):
                continue
            speed = np.linalg.norm(q-p)
            if speed<.1:
                continue
            unit = (q-p)/speed
            normal = np.array([-unit[1],unit[0]])
            dt = seconds-last
            mid = q - seconds*(q-p)/dt
            reach = speed*half/dt
            for k,line in enumerate(f.lines):
                if abs((line.mean(axis=0)-q)@unit)>speed*1.1:
                    continue
                delta = line[1]-line[0]
                length = np.linalg.norm(delta)
                angle = np.rad2deg(np.arcsin(min(1,abs(delta@normal)/length)))
                error = max(abs((line-mid)@normal))
                gap = max(0,max(abs((line-mid)@unit))-reach)
                if angle>8 or error>14 or gap>max(14,.15*length) or reach*2<.65*length:
                    continue
                sat,name,age = records[j]
                cost = error+angle+gap+age
                match = dict(name=name,norad=sat.satnum,kind='Streak',line=k,
                             offset=round(float(error),2),angle=round(float(angle),2),
                             gap=round(float(gap),2),predicted=[(mid-unit*reach).tolist(),(mid+unit*reach).tolist()])
                if j not in best[k] or cost<best[k][j][0]:
                    best[k][j]=(cost,match)
        previous,last = current,seconds
    for options in best.values():
        f.matches.extend(m for _,m in sorted(options.values(),key=lambda x:x[0])[:3])


def analyze(frames,site,catalog,report=print):
    detect(frames,report)
    days=defaultdict(list)
    for f in frames:
        if f.wcs is not None and (f.lines or f.peaks is not None):
            days[datetime.fromtimestamp(f.mid,timezone.utc).date().isoformat()].append(f)
    errors=[]
    for day,batch in days.items():
        report(f"Loading orbits · {day}")
        try:
            records=elements(catalog or archive(day),batch[len(batch)//2].mid)
            if not records:
                raise ValueError("Load a TLE catalog within seven days of capture")
        except Exception as exc:
            errors.append(f"{day} — {exc}")
            continue
        report(f"{len(records):,} orbital records")
        tracks(batch,records,site,report)
        sats = None
        for f in batch:
            if f.lines:
                report(f"Comparing paths · {f.path.name}")
                if sats is None:
                    sats = SatrecArray([r[0] for r in records])
                long_matches(f,sats,records,site)
    return errors

### GUI
from PyQt6 import QtCore as C, QtGui as G, QtWidgets as Q


def sequence_paths(api):
    if not api.is_sequence_loaded():
        return []
    directory = Path(api.get_siril_wd())
    paths = []
    seen = set()
    for i in range(api.get_seq().number):
        name = api.get_seq_frame_filename(i)
        if not name:
            raise ValueError("Sequence has no individual FITS filenames. Choose the lights folder.")
        path = directory / name
        if path.suffix.lower() not in ('.fit','.fits','.fts') or path in seen:
            raise ValueError("Choose a sequence of separate FITS files or open a lights folder.")
        paths.append((i,path))
        seen.add(path)
    return paths


class Scan(C.QThread):
    message = C.pyqtSignal(str)

    def __init__(self, frames, site, catalog):
        super().__init__()
        self.frames = frames
        self.site = site
        self.catalog = catalog
        self.errors = []

    def run(self):
        try:
            self.errors = analyze(self.frames,self.site,self.catalog,self.message.emit)
        except Exception as exc:
            self.errors = [str(exc)]


class Window(Q.QWidget):
    def __init__(self):
        super().__init__()
        self.setWindowTitle('Trail Finder 0.7   /   Deep Sky Josh')
        self.resize(1100,760)
        self.frames = []
        self.catalog = None
        self.job = None
        self.skipped = []
        self.results = []
        self.timer = C.QTimer(self)
        self.timer.timeout.connect(self.advance)
        self.setStyleSheet("""
        QWidget {background:#08111e;color:#edf4ff;font-size:14px}
        QLineEdit, QListWidget, QPushButton, QComboBox {background:#14253a;border:1px solid #31445b;border-radius:6px;padding:8px}
        QPushButton:hover, QListWidget::item:selected {background:#215566}
        QPushButton:disabled {color:#7b899a}
        QListWidget::item {padding:7px}
        QPushButton#primary {background:#73e4c8;color:#081821;font-weight:bold}
        """)
        outer = Q.QVBoxLayout(self)
        outer.setContentsMargins(22,20,22,20)
        controls = Q.QWidget()
        self.controls = controls
        top = Q.QVBoxLayout(controls)
        outer.addWidget(controls)
        actions = Q.QHBoxLayout()
        top.addLayout(actions)
        title = Q.QLabel("Trail Finder")
        title.setStyleSheet('font-size:26px;font-weight:bold;color:#73e4c8')
        actions.addWidget(title)
        actions.addStretch()
        def button(layout,label,callback):
            b = Q.QPushButton(label)
            b.clicked.connect(callback)
            layout.addWidget(b)
            return b
        button(actions,'Open FITS folder',self.choose)
        self.catalog_btn = button(actions,'Load local TLE',self.local)
        button(actions,'Automatic catalog',self.auto)
        self.export_btn = button(actions,'Export JSON',self.export)
        self.export_btn.setEnabled(False)
        self.summary = Q.QLabel('Open a FITS folder or launch from Siril with a sequence loaded.')
        self.summary.setWordWrap(True)
        top.addWidget(self.summary)
        site = Q.QHBoxLayout()
        top.addLayout(site)
        self.fields = []
        for label in ('Latitude °','Longitude ° (west −)','Elevation m'):
            site.addWidget(Q.QLabel(label))
            edit = Q.QLineEdit()
            edit.setMaximumWidth(145)
            edit.textChanged.connect(self.clear_results)
            site.addWidget(edit)
            self.fields.append(edit)
        self.confirm = button(site,'Confirm site & scan',self.scan)
        self.confirm.setObjectName('primary')
        self.confirm.setEnabled(False)
        self.source = Q.QLabel()
        top.addWidget(self.source)
        self.auto()
        self.status = Q.QLabel('Ready')
        self.status.setWordWrap(True)
        outer.addWidget(self.status)
        body = Q.QHBoxLayout()
        outer.addLayout(body,1)
        side = Q.QVBoxLayout()
        body.addLayout(side,2)
        self.filter = Q.QComboBox()
        self.filter.addItems(['Candidates','With trails','All frames'])
        self.filter.currentIndexChanged.connect(self.populate)
        side.addWidget(self.filter)
        self.list = Q.QListWidget()
        self.list.currentRowChanged.connect(self.display)
        side.addWidget(self.list)
        self.image = Q.QLabel('Select an exposure to inspect it')
        self.image.setAlignment(C.Qt.AlignmentFlag.AlignCenter)
        self.image.setMinimumSize(360,360)
        self.image.setSizePolicy(Q.QSizePolicy.Policy.Ignored,Q.QSizePolicy.Policy.Ignored)
        body.addWidget(self.image,3)
        self.details = Q.QLabel()
        self.details.setWordWrap(True)
        self.details.setTextFormat(C.Qt.TextFormat.PlainText)
        outer.addWidget(self.details)
        footer = Q.QHBoxLayout()
        outer.addLayout(footer)
        self.play = button(footer,'Play track',self.toggle)
        self.lookup = button(footer,'Satellite details ↗',self.open_satellite)
        footer.addStretch()
        footer.addWidget(Q.QLabel('Mint ring or line   •   observed      /      Pink cross or line   •   predicted'))
        self.clear_results()
        self.list.itemClicked.connect(self.stop)

    def auto(self):
        self.catalog = None
        self.source.setText('Automatic · GitHub receives the UTC catalog date. Images and location stay local.')
        if hasattr(self,'list'):
            self.clear_results()

    def local(self):
        path,_ = Q.QFileDialog.getOpenFileName(self,'Select a dated TLE catalog')
        if path:
            self.catalog = Path(path)
            self.source.setText('Offline catalog · '+self.catalog.name)
            self.clear_results()

    def choose(self):
        folder = Q.QFileDialog.getExistingDirectory(self,'Choose FITS lights')
        if folder:
            paths = sorted(p for p in Path(folder).rglob('*') if p.suffix.lower() in ('.fit','.fits','.fts'))
            self.load([(None,p) for p in paths])

    def load(self, paths):
        self.clear_results()
        self.frames = []
        self.skipped = []
        for index,path in paths:
            try:
                self.frames.append(read_frame(path,index))
            except Exception as exc:
                self.skipped.append(dict(file=path.name,reason=str(exc),index=index))
        self.frames.sort(key=lambda f:f.mid)
        self.confirm.setEnabled(bool(self.frames))
        sites = {f.site for f in self.frames if f.site}
        if len(sites)==1:
            values = list(map(str,next(iter(sites))))
            message = f"Site found in {sum(f.site is not None for f in self.frames)} headers. Verify for the entire session."
        else:
            values = ['','','0']
            message = 'Mixed sites. Split the folder or enter one correction for every frame.' if sites else 'Enter the observing location.'
        for edit,value in zip(self.fields,values):
            edit.setText(value)
        self.summary.setText(f"{len(self.frames)} lights · {len(self.skipped)} skipped · {message}")
        self.status.setText('Ready to scan' if self.frames else 'No usable FITS lights. Check DATE-OBS and EXPTIME.')

    def stop(self):
        self.timer.stop()
        self.play.setText('Play track')

    def clear_results(self):
        self.stop()
        self.results = []
        self.list.clear()
        self.image.clear()
        self.details.clear()
        self.export_btn.setEnabled(False)
        self.play.setEnabled(False)
        self.lookup.setEnabled(False)
        self.status.setText('Ready')

    def scan(self):
        try:
            lat,lon,height = [float(e.text().strip().replace('−','-')) for e in self.fields]
            if not (-90<=lat<=90 and -180<=lon<=180 and -500<=height<=10000):
                raise ValueError()
        except ValueError:
            self.status.setText('Check latitude (±90), longitude (±180) and elevation (−500 to 10,000 m).')
            return
        self.clear_results()
        self.controls.setEnabled(False)
        self.filter.setEnabled(False)
        for f in self.frames:
            f.matches.clear()
            f.lines.clear()
            f.peaks = None
            if f.note:
                f.wcs = None if f.note.startswith('Alignment') else f.wcs
                f.shift = (0,0)
                f.note = ''
        self.job = Scan(self.frames,(lat,lon,height),self.catalog)
        self.job.message.connect(self.status.setText)
        self.job.finished.connect(self.finish)
        self.job.start()

    def finish(self):
        self.controls.setEnabled(True)
        self.filter.setEnabled(True)
        self.export_btn.setEnabled(True)
        hits = sum(bool(f.matches) for f in self.frames)
        unsolved = sum(f.wcs is None for f in self.frames)
        self.status.setText(f"{hits} frames with candidates · {unsolved} without sky coordinates   "+' '.join(self.job.errors))
        self.filter.setCurrentIndex(0 if hits else 1 if any(f.lines for f in self.frames) else 2)
        self.populate()

    def populate(self):
        self.stop()
        self.list.clear()
        self.image.clear()
        self.details.clear()
        self.results = []
        for f in self.frames:
            if self.filter.currentIndex()==0 and not f.matches:
                continue
            if self.filter.currentIndex()==1 and not (f.lines or f.matches):
                continue
            for m in f.matches or [None]:
                self.results.append((f,m))
                label = m['name'] if m else ('Unmatched trail' if f.lines else 'Frame')
                utc = datetime.fromtimestamp(f.mid-f.exposure/2,timezone.utc).strftime('%H:%M:%S')
                seq = f' · Siril index {f.index}' if f.index is not None else ''
                self.list.addItem(f'{utc}   {label}{seq}\n{f.path.name}')
        if self.results:
            self.list.setCurrentRow(0)

    def display(self,row):
        self.play.setEnabled(False)
        self.lookup.setEnabled(False)
        if row<0 or row>=len(self.results):
            return
        f,m = self.results[row]
        try:
            a = preview(f)
        except Exception as exc:
            self.image.clear()
            self.details.setText(str(exc))
            return
        low,high = np.percentile(a,[30,99.95])
        pixels = (np.arcsinh(np.clip((a-low)/max(high-low,1e-10),0,1)*60)*255/np.arcsinh(60)).astype('uint8')
        h,w = pixels.shape
        img = G.QImage(pixels.data,w,h,w,G.QImage.Format.Format_Grayscale8).convertToFormat(G.QImage.Format.Format_RGB32)
        pen = G.QPainter(img)
        pen.setRenderHint(G.QPainter.RenderHint.Antialiasing)
        pen.setPen(G.QPen(G.QColor('#73e4c8'),2))
        info = f'{f.path.name}   {f.exposure:g} s   {f.note}'
        if m and m['kind']=='Motion':
            self.play.setEnabled(True)
            pen.drawEllipse(C.QPointF(*m['observed']),9,9)
            x,y=m['predicted']
            pen.setPen(G.QPen(G.QColor('#ff91ee'),2))
            pen.drawLine(C.QLineF(x-4,y,x+4,y))
            pen.drawLine(C.QLineF(x,y-4,x,y+4))
            info+=f"\n{m['count']} exposures · scatter {m['scatter']} preview px"
        else:
            for line in ([f.lines[m['line']]] if m else f.lines):
                pen.drawLine(C.QLineF(*line.flatten()))
            if m:
                pen.setPen(G.QPen(G.QColor('#ff91ee'),2,C.Qt.PenStyle.DashLine))
                pen.drawLine(C.QLineF(*np.ravel(m['predicted'])))
                info+=f"\nPath offset {m['offset']} preview px · angle {m['angle']}° · endpoint gap {m['gap']} px"
        pen.end()
        if m:
            self.lookup.setEnabled(True)
            info+=f"   ·   Candidate {m['name']}   /   NORAD {m['norad']}"
        self.details.setText(info)
        self.image.setPixmap(G.QPixmap.fromImage(img).scaled(self.image.size(),C.Qt.AspectRatioMode.KeepAspectRatio,C.Qt.TransformationMode.SmoothTransformation))

    def toggle(self):
        if self.timer.isActive():
            self.stop()
            return
        track = self.results[self.list.currentRow()][1]['track']
        self.queue = [i for i,(_,m) in enumerate(self.results) if m and m.get('track')==track]
        self.play.setText('Stop playback')
        self.advance()
        self.timer.start(420)

    def advance(self):
        if self.queue:
            self.list.setCurrentRow(self.queue.pop(0))
        else:
            self.stop()

    def open_satellite(self):
        m = self.results[self.list.currentRow()][1]
        G.QDesktopServices.openUrl(C.QUrl(f"https://www.n2yo.com/satellite/?s={m['norad']}"))

    def export(self):
        name,_ = Q.QFileDialog.getSaveFileName(self,'Export review','TrailFinder.json','JSON (*.json)')
        if name:
            if Path(name).suffix.lower() != '.json':
                name += '.json'
            data = [dict(file=f.path.name,siril_index=f.index,midpoint_utc=datetime.fromtimestamp(f.mid,timezone.utc).isoformat(),
                         note=f.note,preview_step=f.scale,lines=[line.tolist() for line in f.lines],matches=f.matches) for f in self.frames]
            try:
                Path(name).write_text(json.dumps(dict(frames=data,skipped=self.skipped,errors=self.job.errors),indent=2),encoding='utf8')
            except OSError as exc:
                self.status.setText(str(exc))

    def closeEvent(self,event):
        if self.job and self.job.isRunning():
            event.ignore()
            self.status.setText('Scan in progress. Close after it finishes.')
        else:
            self.stop()
            event.accept()


def main():
    app = Q.QApplication.instance() or Q.QApplication([sys.argv[0]])
    window = Window()
    api = None
    try:
        if IN_SIRIL:
            api = sirilpy.SirilInterface()
            api.connect()
            try:
                paths = sequence_paths(api)
                if paths:
                    window.load(paths)
            except Exception as exc:
                window.status.setText(str(exc))
        window.show()
        app.exec()
    finally:
        if api and api.connected:
            api.disconnect()


if __name__ == '__main__':
    main()
