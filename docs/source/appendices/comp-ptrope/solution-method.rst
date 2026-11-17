.. _comp-ptrope-solution:

Solution Method
===============

Specification
-------------

The structure of a composite polytrope is specified completely by

* a set of :math:`\nreg` polytropic indices :math:`n_{i}`
* a set of :math:`\nreg-1` boundary coordinates :math:`z_{i+1/2}`
* a set of :math:`\nreg-1` density jumps :math:`\Delta_{i+1/2} \equiv \ln [\rho_{i+1}(z_{i+1/2})/\rho_{i}(z_{i+1/2})]`

Although the normalizing densities :math:`\rho_{i,0}` have so far
been left unspecified, it's convenient to choose them as the density
at the beginning of their respective regions.

Solution
--------

The :ref:`structure equations <comp-ptrope-eqns>` may be solved as
an initial value problem. In the first region (:math:`i=1`) this IVP
involves integrating the Lane-Emden equation :eq:`lane-emden` from the
center :math:`z=0` to the first boundary :math:`z=z_{3/2}`, with the
initial conditions

.. math::

   \left.
   \begin{gathered}
   \theta_{i} = 1, \\
   \theta'_{i} = 0, \\
   B_{1} = 1, \\
   t_{1} = 1
   \end{gathered}
   \right\} \quad \text{at}\ z=0

(here, :math:`t_{i} \equiv \rho_{i,0}/\rho_{1,0}`).

The IVP in the intermediate regions (:math:`i = 2,\ldots,\nreg-1`)
involves integrating from :math:`z=z_{i-1/2}` to :math:`z=z_{i+1/2}`,
with initial conditions established from the preceding region via

.. math::

   \left.
   \begin{aligned}
   \theta_{i} &= 1, \\
   \ln t_{i} &= \ln t_{i-1} + n_{i-1} \ln \theta_{i-1} - n_{i} \ln \theta_{i} + \Delta_{i-1/2}, \\
   B_{i} &= \frac{n_{i-1} + 1}{n_{i} + 1} \frac{\theta_{i}^{n_{i}+1}}{\theta_{i-1}^{n_{i-1}+1}} \frac{t_{i}^{2}}{t_{i-1}^{2}} \, B_{i-1}, \\
   \theta'_{i} &= \frac{B_{i}}{B_{i-1}} \frac{t_{i-1}}{t_{i}} \, \theta'_{i-1}.
   \end{aligned}
   \right\} \quad \text{at}\ z=z_{i-1/2}

The IVP in the final region (:math:`i=\nreg`) involves integrating
from :math:`z_{\nreg-1/2}` until :math:`\theta_{\nreg} = 0`. This
point defines the stellar surface, :math:`z=z_{\rm s}`. For some
choices of :math:`n_{i}`, :math:`z_{i+1/2}` and/or
:math:`\Delta_{i+1/2}`, the point :math:`\theta=0` can arise in an
earlier region :math:`i = \nreg_{\rm t} < \nreg`; in such cases, the
model specification must be truncated to :math:`\nreg_{\rm t}`
regions.

Output Grid
-----------

The solution is recorded at a sequence of points :math:`z_{j}`, whose
spacing is set by two parameters: a uniform spacing :math:`\Delta z`
and a logarithmic spacing :math:`\Delta \ln z` (respectively, the
:option:`--dz <build_poly --dz>` and :option:`--dlnz <build_poly
--dlnz>` options of :ref:`build_poly <support-tools-build-poly>`).
Successive points are separated by

.. math::

   z_{j+1} - z_{j} = \max(\Delta z, \Delta \ln z \, z_{j}),

so the points are uniformly spaced near the center, and uniformly
spaced in :math:`\ln z` beyond :math:`z = \Delta z/\Delta \ln z`. Each
region boundary :math:`z_{i+1/2}` and the surface :math:`z_{\rm s}`
is also recorded, with a double point at each boundary.

The logarithmic spacing matters for strongly condensed models. Because
:math:`z` is scaled to the first region, a large negative density
jump :math:`\Delta_{i+1/2}` makes the outer regions extend to very
large :math:`z` (for a red-giant-like model with a small, dense core,
:math:`z_{\rm s}` can be thousands of times :math:`z_{3/2}`). With
uniform spacing alone, resolving the core then requires an enormous
number of points in the envelope; logarithmic spacing keeps the point
count manageable while every point remains an exact solution of the
Lane-Emden equation. The default :math:`\Delta \ln z = 0` gives
uniform spacing everywhere.
