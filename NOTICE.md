# Copyright and third-party notices

Copyright (c) 2026 Michael Millard

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version. See [LICENSE](LICENSE).

## FLUXO

`simulation/matrix_dissipation.jl` is a port of `src/equation/mhd/riemann.f90` from FLUXO at commit `c7e0cc9` (<https://github.com/project-fluxo/fluxo>). Changes are described in the file header.

    Copyright (c) 2016 - 2017 Gregor Gassner
    Copyright (c) 2016 - 2021 Florian Hindenlang
    Copyright (c) 2016 - 2017 Andrew Winters
    Copyright (c) 2020 - 2021 Andrés Rueda

FLUXO is licensed under the GNU General Public License, version 3 or (at your option) any later version.

## Trixi.jl

`simulation/orszag_tang.jl` is adapted from `examples/tree_2d_dgsem/elixir_mhd_orszag_tang.jl` of Trixi.jl v0.18.3 (<https://github.com/trixi-framework/Trixi.jl>). The limiter settings in `simulation/idp_comparison.jl` are from `examples/structured_2d_dgsem/elixir_mhd_orszag_tang_sc_subcell.jl` of the same version. Trixi.jl is distributed under the MIT License:

    MIT License

    Copyright (c) 2020-present The Trixi.jl Authors (see AUTHORS.md in Trixi.jl)

    Permission is hereby granted, free of charge, to any person obtaining a copy
    of this software and associated documentation files (the "Software"), to deal
    in the Software without restriction, including without limitation the rights
    to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
    copies of the Software, and to permit persons to whom the Software is
    furnished to do so, subject to the following conditions:

    The above copyright notice and this permission notice shall be included in all
    copies or substantial portions of the Software.

    THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
    IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
    FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
    AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
    LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
    OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
    SOFTWARE.
