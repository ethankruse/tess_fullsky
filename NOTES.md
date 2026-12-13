# Code review notes: `full_sky.py`

Written 2026-12-12, while sector 87 was being added. Line numbers refer to
`full_sky.py` as it stood then (sector 87 edits not yet committed).

## What the script does

`full_sky.py` builds a mosaic of the whole sky from NASA TESS full-frame
images (FFIs). It's one long script controlled by the flags at the top. In
order, it:

1. **Downloads data.** It runs each `curl` line in `data/download.sh` whose
   output file doesn't exist yet. Each sector has 16 FFIs (4 cameras × 4
   CCDs), all taken near the same time. Kepler/K2 images are downloaded too
   if `addkepler` is on.
2. **Picks files by hemisphere.** It uses the sector number for this. In the
   "split" sectors (42–46 and 70–72), it decides per camera and CCD.
3. **Processes each CCD.** It reads the image and its WCS, finds the sky
   position of every pixel corner, and crops to the 2048² exposed region. It
   converts to ecliptic or galactic coordinates if asked, then flips
   longitude so east is on the left.
4. **Removes corner glow** (`clean.py`). It subtracts a per-sector glow model
   saved in `corners/sectorNN.corner.txt`, scaled by a hand-tuned factor from
   `corners/adjustments.txt`. With `makecorner=True` the script builds that
   model instead: it takes the median of the 16 smoothed corners of one
   sector.
5. **Applies hand fixes.** About 1,300 lines of per-(sector, camera, CCD)
   edits: NaN masks over scattered light, flat brightness offsets, linear
   gradients, saturated-column repairs, and a Jupiter patch for S71 camera 1
   CCD 4.
6. **Plots and saves.** Each CCD is optionally binned 2×2, then drawn with
   `pcolormesh` onto a cartopy map (azimuthal equidistant for one hemisphere,
   Mollweide or Plate Carrée for the full sky) with a log color scale. The
   figure is saved without overwriting older files, or saved once per sector
   to make a GIF.

## Checks that came back clean

- Every sector from 1 to 87 has its download lines, a corner model and
  exactly 16 adjustment rows, with no duplicates.
- In the long `if/elif` chain of fixes (lines 677–1258), no branch repeats an
  earlier (sector, camera, CCD) case, so none is silently skipped.
- The array sizes still line up after the uneven crops and the binning.
- The Jupiter file is in `download.sh`.

## Bugs

- [ ] **The date table stops at sector 83, but sectors 84–87 are now
  processed.** Line 2035 runs `secstarts[isec]` whenever `ii == 0`, even when
  `printdate` is False. Any run whose first file is sector 84 or later raises
  a `KeyError`. For example, the test line `files = glob('*s0087-4-[14]*')`
  would crash if line 350 didn't replace it. With text turned on, every later
  sector also fails at `secends[isec]`.
- [ ] **Wrong date in the label, line 2087.** The `isec == 42` southern label
  prints `secends[27]` where it should be `secends[39]`, so the range "27–39"
  shows the end date of sector 27.
- [ ] **The label logic hasn't kept up with newer sectors** (only matters when
  `notext=False`):
  - South: sectors 70–72 and 87 fall into the `else` branch and print
    "61–{isec}", which wrongly includes sectors 73–86 from the north.
  - North: sector 73 and later prints "40–{isec}", which takes in sectors
    61–69 from the south.
- [ ] **A failed download can poison the cache.** `download.sh` uses
  `curl -C - -L` without `-f`, so an HTTP error saves an HTML page as the
  `.fits` file. An interrupted download leaves a partial file. Either way the
  file now exists, the script never downloads it again, and `fits.open` later
  fails with a confusing error. Fix: add `-f` (`kepler_k2.sh` already has
  it), and/or check that each file opens and is the expected size.
- [ ] **Sector 100 and later will break some lookups.** TESS is past sector
  100 now, so this is close. `f'*s00{cornersec:02d}-*'` (line 319) becomes
  `s00100` and matches nothing, and `xxs[0]` then fails with an `IndexError`.
  Use `s{sec:04d}`. Parsing the sector with `split('-s0')[1][:3]` happens to
  still work, but a regex like `-s(\d{4})-` would be safer.

## Fragile or worth checking

- [ ] **The gradient fixes assume square CCDs.**
  `np.ones_like(data) * np.linspace(..., data.shape[0])` only broadcasts
  because the CCD is square. A gradient fix on one of the cropped CCDs
  (S9/11/12/19/21) would crash. `data += np.linspace(a, b, n)[None, :]` (or
  `[:, None]`) is clearer and works on any shape. Also, the "top, bottom" /
  "left, right" comments don't match the axis each line actually changes; it
  only works because the values were tuned by eye.
- [ ] **Some flat offsets partly cancel out.** S27 camera 1 CCDs 3–4 get +23
  and later −30 (net −7). S27 and S28 camera 1 CCDs 1–2 get +15 then −10.
  Merging them would make the true net shift clear.
- [ ] **Paths depend on where you run the script.** `datadir` is relative to
  the script, but `'data/download.sh'`, `'data/kepler_k2.sh'` and
  `'bluecmap.png'` are relative to the working directory, so running it from
  anywhere else breaks.
- [ ] **`matplotlib.use('TkAgg')` needs a display.** The script only saves
  files, so `'Agg'` is safer and works on headless machines.
- [ ] **Pixels at or below 0 disappear.** With `LogNorm` they are masked, so a
  few large subtractions (e.g. −150, −160) could leave transparent holes
  instead of the darkest color. Clipping to `vmin` before plotting would
  prevent this.
- [ ] **Check the hemisphere for sectors 87–90.** The code treats them as
  south; check this against the TESS pointing plan before adding more
  sectors.
- [ ] **The README is out of date.** It still mentions 16 FFIs, 13 GIF frames
  and the old data location (`data/` rather than `data/downloads/`).

## Structural improvements (larger)

1. **Move the hand fixes into data files.** Almost all ~1,300 lines of
   `if isec == … and icam == … and iccd == …` are one of three things: a
   rectangular NaN mask, a constant offset, or a plane (offset plus row and
   column slopes). They could live in a CSV or YAML file like
   `adjustments.txt` and be applied by about 20 lines of code. That's easier
   to read and diff, and you can't create shadowed or forgotten cases.
2. **Keep sector facts in one table.** Hemisphere, start and end dates, and
   split status are now spread across three places (the hemisphere `if`
   chain, `secstarts`/`secends`, and the label code). One table would fix the
   date-table and label bugs above and make adding a sector a one-line
   change.
3. **Reproject onto a single grid instead of thousands of `pcolormesh`
   calls.** This is likely why the README warns it uses all your RAM.
   Interpolating each CCD onto one output grid (e.g. with the `reproject`
   package) and drawing it once with `imshow` would be much faster and
   lighter. It would also let you choose how overlaps combine (median, or
   best/most recent) rather than whichever CCD happens to be drawn last.
4. **Split the script into functions** (load, clean, fix, plot) so a test run
   can call them directly instead of overwriting `files` inside `if test:`.
   Unused pieces could go: `grab_sector`, the commented-out globs, and
   gradient lines like `linspace(0, 0)` that do nothing.

## Appendix: how reprojection would work (improvement 3)

### Why reprojection makes combining possible

Right now each CCD is drawn **forward**. You compute where every input pixel
corner lands on the sky, and `pcolormesh` paints those cells onto the canvas.
Wherever CCDs overlap, the one drawn last covers the others. A NaN-masked cell
is transparent, so whatever was drawn earlier shows through. In effect the
combine rule is "last valid pixel wins", fixed by the order the files are
processed.

Reprojection works **backward**. You first define the output image: a pixel
grid plus a WCS for the final projection. Then, for each CCD:

1. For every output pixel, compute its sky coordinate.
2. Use the CCD's WCS in reverse to find which input pixel that sky point falls
   on, and interpolate a value there.
3. Output pixels that fall outside the CCD, or on a NaN pixel, get no value.
   You also get a "footprint" array saying which output pixels this CCD
   covered.

Every CCD ends up as an array on **the same output grid**. Each output pixel
then has a list of values, one from each CCD that covered it, and you can
choose how to combine them:

- **`last` or `first`:** reproduces what you get now, but as a deliberate
  choice rather than an accident of file order.
- **`mean`:** keep two running arrays, a sum and a weight count, and divide at
  the end. Memory stays fixed no matter how many CCDs overlap.
- **`median`:** resistant to one CCD in a stack having glow or scattered
  light. It needs all the values at once, though, and near the ecliptic poles
  a pixel can be covered by dozens of sectors. You'd process the output in
  tiles to keep memory down.
- **Feathered weights:** give each CCD a weight that drops to 0 near its edges
  and its glowing corner. Seams then fade out instead of showing as hard
  lines. Of these options, this is the one most likely to replace a lot of the
  NaN masks.
- **Background matching:**
  `reproject.mosaicking.reproject_and_coadd(..., match_background=True)`
  solves for a constant offset per image that makes the overlaps agree. That
  automates the flat "`data -= 30`" style fixes. It only fits constant
  offsets, so the gradient fixes would still be manual, and it needs CCDs to
  overlap enough.

`reproject_and_coadd` does most of this for you: the cutout per CCD, the
footprints, and the combine step. Recent versions also offer `first`, `last`,
`min` and `max`, besides `mean`, `sum` and `median`.

The existing NaN masks keep working unchanged: a NaN pixel just doesn't
contribute.

### The non-square shape

The output array is always a rectangle of pixels, and the sky fills only part
of it:

- **Full-sky Mollweide** is an ellipse inside a 2:1 rectangle.
- **A hemisphere** in azimuthal equidistant is a disk inside a square.

The pixels outside the ellipse or disk don't map to any valid sky position, so
no CCD ever covers them. They stay NaN, and NaN is drawn as transparent
(`cmap.set_bad(alpha=0)`), so you still get a transparent background. About
21% of the pixels are wasted (1 − π/4). The current figure already has the
same empty corners.

How the CCDs land on the output doesn't matter either. Because the mapping
runs backward, each CCD's footprint can be skewed, curved, or wrapped near a
pole and it makes no difference. For speed, `reproject_and_coadd` only works
within each CCD's bounding box on the output.

### Practical details

- **Coordinate frame:** the output WCS sets the frame and projection, e.g.
  `CTYPE = 'GLON-MOL'/'GLAT-MOL'` for galactic Mollweide, or
  `'ELON-ARC'/'ELAT-ARC'` centered on an ecliptic pole for a hemisphere map.
  reproject converts frames itself, so the `SkyCoord` conversion, the
  `lon -= 180` and the east/west flip all go away. East-left is just a
  negative `CDELT1`.
- **The seam:** in this approach the wraparound masking code isn't needed.
  Since every output pixel computes its own sky position, there's no cell
  stretching across the seam.
- **Drawing it:** the combined array already is the image.
  `plt.imsave(path, data, cmap=cmap, vmin=…, vmax=…)` with a `LogNorm` applied
  first gives a PNG with exactly one array pixel per image pixel. No 150-inch
  figure or DPI tuning is needed. For labels, add text in a figure sized to
  match, or draw with astropy's WCSAxes (`projection=wcs`). You could keep
  cartopy, but its Mollweide uses meter-based coordinates, so lining the image
  up would take extra work for little benefit.
- **Resolution and memory:** the current high-res output is about 15000×7500
  px, which is about 450 MB per float32 array. A sum array and a weight array
  together come to around 1 GB, much less than thousands of `pcolormesh`
  objects. At full TESS resolution after 2×2 binning (about 42″ per pixel), it
  would be about 31000×15500, roughly 2 GB per array. That's still possible,
  but you'd want tiles.
- **Downsampling:** when output pixels are bigger than input pixels, plain
  bilinear `reproject_interp` can drop or sparkle faint stars.
  `reproject_adaptive` is anti-aliased and fixes this. The current method has
  the same problem, so this wouldn't make things worse.
- **GIF frames:** with running sum and weight arrays, you can save a frame at
  the end of each sector the same way as now.

### Suggested first test

Reproject two neighboring sectors with `combine_function='last'` and compare
against the current output. If they match, it's safe to experiment with `mean`
and feathered weights.
