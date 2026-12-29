# Coordinate systems

World positions are measured in metres. The domain origin is its lower-left
corner, x increases rightward and y increases upward. A grid of `nx × ny`
cells spans world dimensions `L × H`, with spacings `dx = L/nx` and
`dy = H/ny`. Grid coordinates follow by dividing world coordinates by the
cell spacings.

| Field | Size | World location at index `i,j` |
| --- | --- | --- |
| Pressure and fluid area | `nx × ny` | `((i + ½) dx, (j + ½) dy)` |
| Horizontal velocity `u` | `(nx + 1) × ny` | `(i dx, (j + ½) dy)` |
| Vertical velocity `v` | `nx × (ny + 1)` | `((i + ½) dx, j dy)` |

Indices are zero-based with x varying fastest. A velocity face is open
when both adjacent cells exist and are fluid. A closed face stores a zero
normal velocity, including at all four outer walls. Projection classifies a
cell as solid when its centre is within or on the mathematical circle. The
simulation surface therefore follows the resulting grid edges.

Framebuffer coordinates use the upper-left origin with y increasing down.
Integer pixel indices address the storage. Coverage tests use pixel centres
at half-integer coordinates. The viewport centres the domain in a supplied
rectangle using a uniform scale. Its world origin maps to the lower-left of
the fitted area. The renderer draws the fluid field and analytic solid outline and traces
the analytic circle outline over that field. The presenter independently
fits the finished framebuffer into the Linux window surface.
