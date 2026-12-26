# Thirty parts from the dimensions of a drawing

Relative errors; made by `drawn_check.py --table=...` with sizes and dimensions of `drawn.py`. Volume, centroid and inertia against weighted points, also for other values;
dV/dp for every dimension, multiplied by p / V; nodes: distance of moved boundary nodes from the part made again, divided by the step.

| part | volume, centroid, inertia | dV/dp | elements | smallest angle | mesh volume | nodes against rebuilds | s |
|---|---|---|---|---|---|---|---|
| gusset_bracket | 3e-15 | 3e-13 | 7027 tet10 | 22 | 5e-07 | 6e-12 | 0 |
| ribbed_hub | 3e-14 | 3e-13 | 13870 tet10 | 22 | 2e-06 | 7e-06 | 1 |
| tee_joint | 1e-14 | 2e-13 | 6994 tet10 | 21 | 4e-06 | 1e-08 | 1 |
| lattice_node | 4e-15 | 2e-13 | 9931 tet10 | 22 | 2e-05 | 3e-09 | 1 |
| stringer_runout | 2e-15 | 1e-13 | 5750 tet10 | 20 | 1e-15 | 2e-11 | 1 |
| turbine_blade | 7e-16 | 2e-13 | 25012 tet10 | 11 | 4e-08 | 3e-08 | 2 |
| casting_with_bosses | 6e-15 | 4e-13 | 18667 tet10 | 23 | 3e-06 | 1e-09 | 1 |
| stepped_shaft | 5e-15 | 1e-13 | 15409 tet10 | 14 | 5e-06 | 1e-11 | 1 |
| coped_beam | 3e-14 | 3e-13 | 21784 tet10 | 21 | 6e-06 | 1e-10 | 2 |
| dome_bulkhead | 4e-16 | 3e-13 | 562 quad8 | 61 | 3e-06 | 5e-10 | 0 |
| tapered_clevis | 2e-15 | 3e-13 | 3149 tet10 | 23 | 3e-07 | 2e-09 | 0 |
| slotted_fork | 3e-15 | 3e-13 | 4444 tet10 | 23 | 1e-06 | 6e-12 | 0 |
| y_joint | 1e-14 | 5e-13 | 7938 tet10 | 21 | 4e-06 | 4e-06 | 1 |
| eye_bolt | 9e-15 | 2e-13 | 8479 tet10 | 29 | 2e-05 | 5e-09 | 1 |
| pocketed_panel | 5e-14 | 1e-12 | 12815 tet10 | 18 | 2e-04 | 2e-10 | 12 |
| fuselage_panel | 2e-12 | 1e-11 | 22633 tet10 | 22 | 1e-10 | 3e-08 | 2 |
| bent_channel | 4e-15 | 9e-13 | 14759 tet10 | 20 | 4e-06 | 2e-11 | 1 |
| vbelt_pulley | 3e-15 | 7e-13 | 15427 tet10 | 20 | 1e-06 | 4e-11 | 1 |
| corrugated_core | 7e-15 | 1e-12 | 16731 tet10 | 20 | 4e-16 | 5e-11 | 1 |
| tee_stiffened_sheets | 9e-16 | 4e-16 | 682 quad8 | 73 | 9e-16 | 3e-10 | 0 |
| raised_face_flange | 3e-15 | 1e-13 | 16566 tet10 | 20 | 2e-06 | 2e-11 | 1 |
| countersunk_strap | 1e-15 | 5e-13 | 5229 tet10 | 22 | 2e-06 | 2e-11 | 0 |
| flanged_elbow | 6e-15 | 9e-14 | 20533 tet10 | 20 | 8e-06 | 7e-12 | 1 |
| rib_lightening_holes | 6e-15 | 3e-13 | 9903 tet10 | 21 | 6e-07 | 1e-09 | 1 |
| swept_wing_box | 2e-14 | 1e-12 | 58586 tet10 | 21 | 2e-15 | 3e-11 | 12 |
| vessel_with_nozzle | 3e-14 | 4e-13 | 10242 tet10 | 22 | 3e-06 | 2e-10 | 1 |
| joggled_clip | 2e-14 | 2e-13 | 2867 tet10 | 22 | 9e-07 | 1e-09 | 0 |
| bearing_block | 1e-14 | 3e-13 | 9685 tet10 | 16 | 4e-06 | 3e-11 | 1 |
| bolted_splice | 3e-15 | 1e-13 | 4166 hex20 | nan | 1e-06 | 6e-10 | 2 |
| open_hole_coupon | 1e-15 | 2e-13 | 1020 hex20 | nan | 4e-07 | 3e-11 | 0 |
