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

   Grid spacing in polytropic coordinate.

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

Examples
--------

To build a simple (complete) polytrope with :math:`\npoly=3`, run :program:`build_poly` as follows:

.. code-block:: console

   $ $GYRE_DIR/bin/build_poly --n_poly=3 --dz=0.01 poly.simple.h5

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

   $ $GYRE_DIR/bin/build_poly --n_poly=3,1.5 --z_b=1.4 --Delta_b=-0.5 --dz=0.01 poly.composite.h5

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
6,083 points; without the :option:`--dlnz` option, the same
:option:`--dz` would require 160,289 points. The model is visualized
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
