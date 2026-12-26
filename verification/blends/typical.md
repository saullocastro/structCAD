# Typical requests in structCAD and OCCT

Written by `typical_table.py`, where the words of the columns "checked by" are explained. Volumes in mm^3, times in ms for the blends, shells, offsets, thickenings and drafts alone. Gradient: the largest relative difference of the exact derivatives of the volume to rebuilt parts.

Over the 67 requests that both programs make, structCAD takes 0.24 s and OCCT 0.55 s.

| checked by | structCAD | OCCT |
|---|---|---|
| formula | 36 | 18 |
| balls | 32 | 28 |
| own shape | 6 | 11 |
| other | 4 | 5 |
| rays | 4 | 1 |
| refused | 3 | 17 |
| invalid or wrong | 0 | 5 |

| group | request | structCAD | checked by | ms | gradient | OCCT | checked by | ms |
|---|---|---|---|---|---|---|---|---|
| pocket | `pocket_uprights` | 116618.0533 | formula | 0 | 3e-11 | 116618.0533 | formula | 3 |
| pocket | `pocket_one_radius` | 117055.9059 | formula | 1 | 7e-12 | 117055.9059 | formula | 5 |
| pocket | `pocket_two_radii` | 117527.6423 | formula | 1 | 5e-12 | 117527.6423 | formula | 5 |
| pocket | `pocket_larger_floor` | 118133.1379 | own shape (65 % free) | 52 | 1e-09 | 117917.6842 | own shape (23 % free) | 12 |
| pocket | `pocket_outline_floor` | 117527.6423 | formula | 0 | 5e-12 | 117527.6423 | formula | 4 |
| pocket | `pocket_ball_corners` | 120052.2016 | formula | 0 | 2e-12 | 120052.2016 | formula | 4 |
| pocket | `pocket_island` | 119117.9324 | formula | 0 | 3e-11 | 119117.9324 | formula | 5 |
| pocket | `pocket_floor_and_rim` | 116332.2336 | other | 1 | 2e-10 | 116332.2336 | other | 6 |
| pocket | `pocket_open_side` | 116802.6433 | balls | 0 | 2e-11 | 116802.6433 | balls | 3 |
| pocket | `pocket_two_levels` | 140813.6639 | balls | 0 | 2e-11 | 140813.6639 | balls | 8 |
| pocket | `pocket_two_levels_flush` | 132302.5252 | balls | 6 | 2e-11 | 132302.5252 | balls | 16 |
| pocket | `pocket_drafted` | 121188.3572 | balls | 1 | 3e-11 | 121188.3570 | balls | 6 |
| casting | `casting_one_radius` | 109212.0408 | balls | 0 | 3e-11 | 109212.0412 | balls | 6 |
| casting | `casting_two_radii` | 108863.2160 | balls | 4 | 1e-10 | 108863.2171 | balls | 17 |
| casting | `casting_boss` | 45356.9822 | balls | 1 | 2e-10 | 45356.9822 | balls | 1 |
| casting | `draft_after_foot` | 61773.8341 | balls | 2 | 2e-11 | - | refused | - |
| casting | `draft_rounded_block` | 113765.4212 | formula | 1 | 4e-11 | 113765.4212 | formula | 3 |
| casting | `draft_both_sides` | 191659.8127 | formula | 0 | 2e-12 | - | refused | - |
| casting | `draft_stepped_line` | - | refused | - | - | - | refused | - |
| casting | `draft_sloped_line` | 191815.6526 | formula | 1 | 3e-11 | - | refused | - |
| casting | `draft_rib_and_blends` | 57147.5987 | balls | 0 | 3e-12 | 57147.5987 | balls | 5 |
| bracket | `bracket_bend` | 20442.0352 | formula | 2 | 6e-13 | 20442.0352 | formula | 3 |
| bracket | `bracket_gusset` | 24452.4739 | balls | 4 | 3e-11 | 24452.4736 | balls | 6 |
| bracket | `bracket_gusset_two_radii` | 24437.5633 | balls | 2 | 5e-12 | 24437.5632 | balls | 6 |
| bracket | `bracket_gusset_sides_only` | 24258.5068 | balls | 0 | 2e-11 | 24258.5067 | balls | 4 |
| bracket | `flange_holes_in_blend` | 79416.1966 | balls | 0 | 2e-11 | 79416.1966 | balls | 1 |
| bracket | `flange_blend_after_holes` | 79416.1966 | balls | 22 | 1e-11 | - | refused | - |
| feature | `foot_after_hole` | 66037.3923 | formula | 6 | 1e-11 | 66030.4898 | wrong: -1e-04 to the formula | 5 |
| feature | `foot_after_pocket` | 64156.4335 | formula | 4 | 5e-12 | - | refused | - |
| feature | `foot_after_slot` | 65728.4345 | formula | 4 | 2e-11 | 65728.4345 | formula | 2 |
| feature | `foot_after_boss` | 69559.7150 | formula | 4 | 5e-12 | - | refused | - |
| feature | `rim_after_hole` | 95121.8815 | formula | 4 | 2e-11 | - | refused | - |
| feature | `rim_after_notch` | 94956.4567 | formula | 2 | 8e-12 | - | refused | - |
| feature | `chamfer_after_hole` | 66185.5770 | formula | 4 | 2e-11 | - | refused | - |
| bracket | `lug` | 20309.2803 | other | 0 | 8e-12 | 20309.2803 | other | 4 |
| bracket | `racetrack_foot` | 41080.9675 | balls | 0 | 2e-11 | 41080.9675 | balls | 1 |
| bracket | `bent_sheet_one_side` | 4828.3185 | formula | 9 | 2e-11 | 5289.2661 | invalid, wrong: +1e-01 to the formula | 13 |
| rib | `rib_on_web` | 49947.2656 | balls | 0 | 6e-12 | 49947.2656 | balls | 7 |
| rib | `rib_on_web_two_radii` | 49823.6119 | balls | 1 | 4e-11 | 49823.6119 | balls | 7 |
| rib | `rib_on_web_sides` | 49930.5001 | balls | 0 | 4e-12 | 49930.5001 | balls | 5 |
| rib | `rib_sloped_end` | 26135.6814 | balls | 6 | 8e-10 | 26135.6814 | balls | 4 |
| rib | `rib_full_round` | 31613.7167 | formula | 2 | 5e-13 | - | refused | - |
| rib | `rib_round_top_and_foot` | 32118.0310 | formula | 0 | 2e-11 | 32118.0310 | formula | 6 |
| rib | `ribs_crossing` | 51188.1330 | balls | 6 | 4e-12 | 51188.1330 | balls | 12 |
| rib | `rib_rounded_ends` | 27060.4349 | balls | 1 | 3e-10 | 27060.4349 | balls | 6 |
| boss | `boss_on_skin` | 36224.4276 | balls | 3 | 9e-10 | 36224.4430 | other | 8 |
| boss | `boss_on_skin_bored` | 34682.4897 | other | 5 | 9e-10 | 34682.5052 | other | 8 |
| boss | `boss_inclined` | 38379.1154 | balls | 3 | 1e-10 | 38378.8812 | own shape (12 % free) | 2 |
| boss | `boss_on_sphere` | 273055.4304 | balls | 1 | 1e-09 | 273055.4305 | balls | 2 |
| boss | `boss_half_in_wall` | 45218.1478 | balls | 7 | 2e-11 | 45218.1478 | balls | 6 |
| boss | `boss_tangent_to_side` | - | refused | - | - | - | refused | - |
| panel | `panel_blades` | 90840.2664 | formula | 0 | 8e-12 | 90840.2664 | formula | 13 |
| panel | `panel_runout` | 67285.8173 | balls | 0 | 1e-11 | 67285.8173 | balls | 9 |
| panel | `panel_tee` | 49886.9472 | formula | 0 | 1e-11 | 49886.9472 | formula | 8 |
| panel | `panel_orthogrid` | 88669.1805 | formula | 3 | 3e-11 | 88669.1805 | formula | 29 |
| panel | `panel_isogrid` | 94120.3756 | balls | 0 | 3e-11 | 94120.3756 | balls | 6 |
| panel | `panel_isogrid_two_radii` | 95202.7477 | balls | 1 | 4e-11 | 95202.7477 | balls | 6 |
| panel | `panel_curved_skin` | 45178.3191 | balls | 8 | 8e-11 | 45178.3191 | balls | 22 |
| corner | `corner_three_radii` | 118727.1875 | own shape (56 % free) | 12 | 5e-10 | 118832.6565 | own shape (17 % free) | 3 |
| corner | `corner_two_radii` | 119101.7280 | balls | 0 | 8e-11 | 119101.7280 | balls | 2 |
| corner | `block_two_radii` | 117412.2246 | formula | 0 | 3e-11 | 117412.2246 | formula | 4 |
| corner | `corner_four` | 191868.5225 | own shape (49 % free) | 13 | 3e-10 | 191874.7213 | own shape (33 % free) | 18 |
| corner | `corner_four_two_adjacent` | 191934.9862 | rays | 3 | 5e-09 | 191934.0407 | own shape (24 % free) | 16 |
| corner | `corner_four_two_opposite` | 191936.5040 | own shape (share not measured) | - | 3e-07 | 191936.4863 | own shape (35 % free) | 13 |
| corner | `corner_four_one` | 191966.8374 | rays | 1 | 2e-11 | 191966.8374 | rays | 1 |
| corner | `corner_four_three` | 191904.8802 | rays | 6 | 1e-08 | 191903.3715 | own shape (26 % free) | 14 |
| corner | `corner_five_three` | 188599.8925 | rays | 6 | 6e-08 | 188599.2338 | own shape (25 % free) | 25 |
| corner | `corner_six_two_radii` | 206188.4485 | own shape (59 % free) | 22 | 5e-10 | 206194.4049 | own shape (32 % free) | 27 |
| corner | `corner_four_two_chamfered` | 191566.0387 | own shape (29 % free) | 1 | 8e-11 | 191564.2369 | own shape (35 % free) | 20 |
| corner | `step_convex_concave` | - | refused | - | - | 136068.4343 | own shape (18 % free) | 4 |
| corner | `step_inner_edge_only` | 136096.8732 | balls | 0 | 1e-10 | 136096.8732 | balls | 2 |
| shell | `shell_rounded_box` | 19841.4271 | formula | 3 | 9e-12 | 19841.4271 | formula | 11 |
| shell | `shell_two_radii` | 20911.4744 | formula | 4 | 2e-11 | 20911.4744 | formula | 11 |
| shell | `shell_thicker_than_blend` | 30810.2962 | formula | 3 | 3e-11 | 30810.2962 | formula | 17 |
| shell | `shell_open_through_blend` | 24931.3272 | formula | 3 | 1e-10 | 118351.8579 | wrong: +4e+00 to the formula | 9 |
| shell | `shell_window_in_blend` | 18723.8345 | balls | 3 | 7e-12 | 18723.8345 | balls | 11 |
| shell | `shell_boss_and_step` | 24493.9467 | formula | 1 | 6e-12 | 24493.9467 | formula | 4 |
| shell | `offset_blends_vanish` | 78144.0000 | formula | 2 | 6e-13 | 74627.9375 | invalid, wrong: -4e-02 to the formula | 19 |
| shell | `offset_round_joints` | 42581.8405 | formula | 3 | 2e-13 | 42581.8405 | invalid, formula | 8 |
| shell | `thicken_tee_one_side` | 6640.0000 | formula | 0 | 1e-12 | - | refused | - |
| shell | `thicken_curved_one_side` | 4448.2300 | other | 0 | 2e-12 | 4448.2300 | other | 2 |
| casting | `draft_round_boss_blended` | 64541.6966 | formula | 4 | 3e-11 | - | refused | - |
| casting | `draft_wall_blended` | 82832.0528 | formula | 1 | 2e-11 | - | refused | - |
| shared | `shared_boss_foot` | 59587.8990 | formula | 3 | 4e-12 | - | refused | - |
| shared | `shared_blades` | 45695.3100 | formula | 8 | 6e-12 | - | refused | - |
