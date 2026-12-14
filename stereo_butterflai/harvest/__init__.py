"""W1: harvest and ingest.

Turns the live JHU/APL FITS archive into the time-indexed 0.4 deg/px cube that
every later workstream reads.

The risk here is not difficulty -- OUTLINE section 4 calls W1 "mostly
engineering with known answers" -- it is SILENT CORRUPTION: a mis-parsed
timestamp, a truncated download, a frame written at the wrong cube index, or a
coverage gap mistaken for data.  Every module below exists to make one of those
loud rather than to make the harvest fast.

Modules:
  index    the archive listing, parsed and snapshotted
  mirror   the polite, resumable, verifying downloader
  runner   lock / log / state / detach, so a long job survives a disconnect
  qc       per-frame statistics and the QC flag vocabulary
  cadence  the nominal 12 h slot grid and the observing-gap table
  ingest   read -> QC -> reduce -> cube, in parallel, resumable
"""
