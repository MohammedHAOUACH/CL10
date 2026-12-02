/-
What the paper prints as the root layer, decided as arithmetic on booked
integers.

The earlier layers certify the exact-identity world and the phenomenological
laws read off it. They never state the *root* relations the consolidated paper
prints — that the binary icosahedral group is the double cover of the
icosahedral group, that the E8 Weyl order factors over the Coxeter exponents,
that the closed dodecahedral cell satisfies Euler's relation, that the
element-order census of the pentagon-closure group exhausts it, and that the
independent engine censuses land on the same numbers. This module states those
laws as *decided arithmetic on booked integers*: every statement below relates
two readings, in general from two different artefacts, and each of them is an
integer the artefact itself books.

Every literal is an exported booked reading: `LEAN/export_data.py` reads the
archived result JSONs of V336 (`v336_two_five_root`: the order of `2.I`, the
order of the E8 Weyl group), V345 (`v345_dodecahedral_closed_sphere`: the closed
cell's faces, edges and adjacency triangles), V356
(`v356_pentagon_closure_free_clock`: the pentagon-closure group order and its
element-order census), V439 (`v439_ordered_stage_class_root_scan`: the cyclic
classes of the ordered stage), V339 (`v339_icosahedral_cell`: the icosahedral
cell group order) and V244 (`v244_icosahedral_node_census`: the node census'
group order), and books them in `CL10/Data.lean` as the exact integers they are.

Nothing here measures anything new, and nothing here is a float: every number
the six artefacts book is already an exact integer — including the Weyl order,
which V336 reads from the Coxeter-exponent product and books with its
factorization — so each law below is a kernel decision. The root layer's other
booked relation, the non-abelian cost of V120/V121, is written with `exp` values
and stays outside the formalization.
-/
import CL10.Data
import Mathlib

namespace CL10.Root

/-! ## 1. The double cover and the Weyl order -/

/-- `2.I` is the double cover of the icosahedral group, at the booked orders:
the `120` of V336 (`data.order_2I`, the closure of the face/vertex icosahedral
pair, centre of order `2`) is twice the `60` V339 books for the icosahedral cell
group (`data.group_order`, the `(2,3,5)` presentation) — the covering relation
read off two artefacts' own integers. -/
theorem twoI_double_cover_of_icosa : twoIOrder = 2 * cellGroupOrder := by
  decide

/-- The E8 Weyl order in closed form: the booked `696729600` (V336,
`data.weyl_order`) is `2^14 · 3^5 · 5^2 · 7` — the Coxeter-exponent product
`prod (e_i + 1)` over the E8 exponents `1, 7, 11, 13, 17, 19, 23, 29` that the
same artefact computes and books with this factorization. -/
theorem weylE8_order_closed_form : weylE8Order = 2 ^ 14 * 3 ^ 5 * 5 ^ 2 * 7 := by
  decide

/-! ## 2. The closed cell and the census that exhausts the group -/

/-- Euler's relation on the closed dodecahedral cell: the booked faces `12` plus
the booked adjacency triangles `20` (the 20 vertices of the dodecahedron) are the
booked edges `30` plus `2` — V345's three counts, one arithmetic, the `+ 2`
being the booked Euler characteristic of a closed sphere with no walls. -/
theorem dodeca_closed_cell_euler :
    dodecaFaces + dodecaTriangles = dodecaEdges + 2 := by
  decide

/-- The element-order census exhausts the pentagon-closure group: the booked
counts of elements of order `1, 2, 3, 5, 6, 10` (V356, `data.ih_order_census`,
the census of all `120` elements — the `60` rotations and the inversion coset)
sum to the booked group order of the same artefact. A census that leaves an
element out, or counts one twice, fails here. -/
theorem pentagon_census_partitions_group :
    pentagonOrderCensus.sum = pentagonGroupOrder := by
  decide

/-! ## 3. The independent censuses land on the same numbers -/

/-- The two engines' order censuses agree: the order of `2.I` booked by V336
(`data.order_2I`) is the number of proved cyclic-conjugacy classes of the `720`
stage orderings on the booked ray that V439 books (`data.ray_class.n_orders`,
the `729`-member ray quotiented to `120` classes) — two artefacts, one number. -/
theorem engine_order_censuses_agree : twoIOrder = scanOrders := by
  decide

/-- The two icosahedral group censuses agree: the group order V339 books for the
icosahedral cell (`data.group_order`, the `(2,3,5)` presentation) is the group
order the node census V244 books (`data.group.order`, element orders
`[1, 2, 3, 5]`) — the same `60`, read from two artefacts. -/
theorem icosa_group_censuses_agree : cellGroupOrder = nodeGroupOrder := by
  decide

end CL10.Root
