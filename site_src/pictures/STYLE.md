# Catalogue drawings

Draw a section that explains the machine at a glance. Start with the magnets,
then the field, the plasma and one motion. Use the audited catalogue brief,
description and caption. Keep the verdict in the text.

## Canvas and colour

Use a 960 × 540 SVG with explicit dimensions and viewBox. Build the four files
from one drawing. Add the label group only to the explanatory pair. Keep a
title and description in every file. Proof the dark version first, then the
light version, at 340 and 760 px wide. Check the unlabelled card at 250 px.

Read these variables from the two screen palettes in `site_src/site.css` at
build time. The table gives the reference swatches.

| Use | Variable | Dark | Light |
|---|---|---|---|
| Background | paper | #141c23 | #ffffff |
| Section face | panel | #202b34 | #f3f6f8 |
| Hardware and labels | ink | #e5ebef | #303841 |
| Field and leaders | muted | #b4c4cf | #52606c |
| Plasma | blue | #89ceff | #176497 |
| Main path or trapped particle | orange | #ffb284 | #aa430a |
| Incoming beam, fresh fuel or store | green | #7dddc4 | #146f60 |

## Line work

- Show and label the magnets. Cut a ring into paired hatched sections with
  2.4-unit outlines and diagonal 1.3-unit hatching on an 8-unit pitch. Show
  the hidden arc across the plasma at 36% opacity. Use generic winding
  positions when the arrangement is unspecified. Never imply a measured count.
- Compute the bends. Use 1.5 and 2.3 units for the two edges of a wall,
  a fine chain-dash for the axis and 1.4–1.9 units for field lines. Keep
  nested loops closed. Separate field lines from the hardware.
- Grade the plasma with translucent blue layers. Intensify a plug towards
  its centre and mark its edge with a fine dashed contour. Show the physical
  trouble spot in place, for example a cluster of retained helium ions.
- Follow the complete particle path, including its turn. Use a 3.5-unit line
  and a sharp 19 × 16 head tangent to the path. Keep it inside the available
  space and clear of all hardware and text. Use a narrow green beam.
- Set up to six horizontal labels in regular DejaVu Sans at 37 units
  (13.1 px at phone width). Use up to three plain words per label. Leave
  clear space above and below the machine. Run 1.6-unit leaders to a dot of
  radius 3 on the named part. Shorten or omit a label before shrinking it.
- For a spatial machine, project the actual geometry into a simple section.
  Describe the simplification in a pinned `picture_note` under the caption
  only when the chapter supports the wording.

The production entry point is `scripts/make_concept_pictures.py --sections-only`.
The geometry and proof renderer live in `scripts/catalogue_sections.py`.
Use the CPU launcher and pass `--proof` with the Inkscape executable path.
