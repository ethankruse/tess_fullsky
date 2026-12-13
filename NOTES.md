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
