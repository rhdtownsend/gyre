.. _support-tools-build-poly:

build_poly
==========

.. program:: build_poly

Synopsis
--------

.. code-block:: text

   build_poly POLY_FILE [options]

Description
-----------

The :program:`build_poly` tool constructs a :ref:`composite polytrope
<comp-ptrope>`, and writes it to a file in the :ref:`POLY
<poly-file-format>` format.

Options
-------

.. option:: -h, --help

   Print a summary of options.

.. option:: -n, --n_poly=N_POLY[,N_POLY...]

   Polytropic indices :math:`\npoly` (either a single value, or a
   comma-separated list of values, one for each region).

.. option:: -G, --Gamma_1=GAMMA_1

   Adiabatic index :math:`\Gamma_{1}`.

.. option:: -A, --Gamma_A=GAMMA_A

   Adiabatic index :math:`\Gamma_{A}` used when evaluating :math:`\As` structure coefficient

.. option:: -z, --z_b=Z_B[,Z_B...]

   Polytropic coordinate of region boundaries.

.. option:: -D, --Delta_b=DELTA_B[,DELTA_B...]

   Logarithmic density jumps at region boundaries.

.. option:: --theta_s=THETA_S

   Surface polytropic variable value.

.. option:: -d, --dz=DZ

   Grid spacing in polytropic coordinate (see
   :ref:`support-tools-build-poly-grid`). Exactly one of
   :option:`--dz` and :option:`--N` must be specified.

.. option:: -N, --N=N

   Number of grid points, spaced uniformly in polytropic coordinate
   from the center to the surface (both inclusive; see
   :ref:`support-tools-build-poly-grid`). For composite
   polytropes, the double point at each region boundary is added to
   these N points (replacing any grid point that coincides with the
   boundary). Cannot be combined with :option:`--dz` or
   :option:`--dlnz`.

.. option:: -l, --dlnz=DLNZ

   Logarithmic grid spacing in polytropic coordinate. Where
   :math:`\text{DLNZ} \times z` exceeds DZ, the spacing between points
   is :math:`\text{DLNZ} \times z` rather than DZ, so points are
   uniform in :math:`\ln z` far from the origin. This keeps the number
   of points manageable for composite polytropes whose outer regions
   extend to very large :math:`z` (for instance, models with a
   centrally condensed core). Defaults to 0, giving uniform spacing
   DZ everywhere.

.. option:: -t, --toler=TOLER

   Tolerance of Lane-Emden equation solver.

.. _support-tools-build-poly-grid:

Output Grid
-----------

:program:`build_poly` records the solution of the Lane-Emden equation
(see :ref:`comp-ptrope-solution`) at a sequence of points
:math:`z_{j}`. Their spacing is set either by the :option:`--dz` and
:option:`--dlnz` options, or by the :option:`--N` option.

With :option:`--dz` and :option:`--dlnz`, which set a uniform spacing
:math:`\Delta z` and a logarithmic spacing :math:`\Delta \ln z`,
successive points are separated by

.. math::

   z_{j+1} - z_{j} = \max(\Delta z, \Delta \ln z \, z_{j}),

starting from :math:`z_{1} = 0`. The points are therefore uniformly
spaced near the center, and uniformly spaced in :math:`\ln z` beyond
:math:`z = \Delta z/\Delta \ln z`.

With :option:`--N`, the solution is instead recorded at the
:math:`N` uniformly spaced points

.. math::

   z_{j} = \frac{j-1}{N-1} \, z_{\rm s} \qquad (j=1,\ldots,N).

In either case, the surface :math:`z_{\rm s}` is also recorded, along
with a double point at each region boundary; any grid point lying very
close to a region boundary or the surface is replaced by the boundary
or surface point itself.

To construct the model, :program:`build_poly` solves the Lane-Emden
equation in two stages. The first integrates outward from the center
to locate :math:`z_{\rm s}`, and records :math:`\theta`,
:math:`\theta'` and the scaling constant :math:`B` at the start of
each region. The second integrates each region separately, starting
from these values, and records the solution at the grid points that
fall within the region.

The logarithmic spacing matters for strongly condensed models. Because
:math:`z` is scaled to the first region, a large negative density
jump (:option:`--Delta_b`) makes the outer regions extend to very
large :math:`z` (for a red-giant-like model with a small, dense core,
:math:`z_{\rm s}` can be thousands of times the first boundary
coordinate given by :option:`--z_b`). With uniform spacing alone,
resolving the core then requires an enormous number of points in the
envelope; logarithmic spacing keeps the point count manageable while
every point remains an exact solution of the Lane-Emden equation. The default :math:`\Delta \ln z = 0` gives
uniform spacing everywhere.

Examples
--------

To build a simple (complete) polytrope with :math:`\npoly=3`, run :program:`build_poly` as follows:

.. code-block:: console

   $ $GYRE_DIR/bin/build_poly --n_poly=3 --N=1000 poly.simple.h5

This model, written to the file :file:`poly.simple.h5`, is visualized in the figure below.

.. _fig-poly-simple:

.. figure:: fig_poly_simple.svg
   :alt: Plot showing the structure of the simple polytrope model
   :align: center

   Plot of the Lane-Emden solution variable :math:`\theta`, density
   :math:`\rho`, pressure :math:`P` and interior mass :math:`M_{r}` as a
   function of radial coordinate, for the simple
   polytrope. (:download:`Source <fig_poly_simple.py>`)

To build a composite polytrope, comprising two regions (inner
:math:`\npoly=3`, outer :math:`\npoly=1.5`) separated by a density
discontinuity, run :program:`build_poly` as follows:

.. code-block:: console

   $ $GYRE_DIR/bin/build_poly --n_poly=3,1.5 --z_b=1.4 --Delta_b=-0.5 --N=1000 poly.composite.h5

This model, written to the file :file:`poly.composite.h5`, is visualized in the figure below.

.. _fig-poly-comp:

.. figure:: fig_poly_composite.svg
   :alt: Plot showing the structure of the simple polytrope model
   :align: center

   Plot of the Lane-Emden solution variable :math:`\theta`, density
   :math:`\rho`, pressure :math:`P` and interior mass :math:`M_{r}` as a
   function of radial coordinate, for the composite polytrope. Note
   the density discontinuity, and the associated discontinuities in
   the gradients of the pressure and interior mass. Note also that
   :math:`\theta` restarts at unity at the region boundary, as
   described in :ref:`comp-ptrope-solution`. (:download:`Source
   <fig_poly_composite.py>`)

Composite polytropes can also represent centrally condensed stars,
such as red giants, with a small dense core surrounded by an extended
envelope. A large negative density jump makes the envelope extend to
very large polytropic coordinate (see :ref:`comp-ptrope-solution`),
so the :option:`--dlnz` option should be used to keep the number of
points manageable. To build such a model, with 30% of its mass in an
:math:`\npoly=3` core occupying less than 0.4% of the radius, and an
:math:`\npoly=1.5` envelope, run :program:`build_poly` as follows:

.. code-block:: console

   $ $GYRE_DIR/bin/build_poly --n_poly=3,1.5 --z_b=6 --Delta_b=-2.527275 --dz=0.01 --dlnz=0.001 poly.condensed.h5

This model, written to the file :file:`poly.condensed.h5`, contains
6,082 points; without the :option:`--dlnz` option, the same
:option:`--dz` would require 160,288 points. The model is visualized
in the figure below.

.. _fig-poly-condensed:

.. figure:: fig_poly_condensed.svg
   :alt: Plot showing the structure of the centrally condensed composite polytrope model
   :align: center

   Log-log plot of the Lane-Emden solution variable :math:`\theta`,
   density :math:`\rho`, pressure :math:`P` and interior mass
   :math:`M_{r}` as a function of radial coordinate, for the centrally
   condensed composite polytrope. The density drops by more than ten
   orders of magnitude from the center to the outer envelope.
   (:download:`Source <fig_poly_condensed.py>`)
