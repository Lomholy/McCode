/*******************************************************************************
*
*  McStas, neutron ray-tracing package
*
* Library: share/strain-expr-lib.h
*
* %Identification
* Written by: Daniel Lomholt Christensen
* Date: 28/12/2026
* Origin: Niels Bohr Institute @ UCPH
*
* Position-dependent strain tensor of the Union processes, given as one string:
* six tinyexpr expressions of x, y, z (m) and t (s) separated by semicolons,
*
*   "e_xx; e_yy; e_zz; e_xy; e_xz; e_yz"
*
* with tensor, not engineering, shear strains; or, without a semicolon, the name of a
* text file, with comments from # to the end of the line, which holds either
*
* - the six expressions, one per line, or
* - the strain on a grid, e.g. from a finite element calculation, one node per line:
*     x y z e_xx e_yy e_zz e_xy e_xz e_yz
*   separated by spaces, tabs or commas, with x, y, z in m. The nodes are all combinations
*   of the x, y and z values, which need not be equidistant, in any order. The strain is
*   interpolated linearly along each axis; outside the grid it is that of the nearest point
*   of the grid. An axis with one value gives a strain that does not depend on it.
*
* "" is no strain.
*
* Usage: %include "strain-expr-lib" in the SHARE section of the component. strain_read,
* strain_compile and strain_free run on the CPU. strain_at, strain_along and
* strain_cone_factor also run on a GPU: they only read the field, which all particles
* share, and the tensor belongs to the caller. The expressions and the grid are on the
* heap, which the GPU reaches as managed memory (-gpu=managed, the default of McStas).
*
*******************************************************************************/

%include "read_table-lib"
%include "tinyexpr"

#ifndef STRAIN_EXPR_LIB_H
#define STRAIN_EXPR_LIB_H

struct strain_field {
  te_expr* expr[6];  // expressions of e_xx, e_yy, e_zz, e_xy, e_xz, e_yz, NULL for 0
  double* grid;      // strain at node [ix][iy][iz][component], NULL without a grid file
  double* axis[3];   // increasing x, y and z values of the grid
  int n_axis[3];     // number of values of each axis
  int has_strain;    // 1 if any expr is not NULL, or with a grid
  int uses_point;    // 1 with a grid, or if any expression compiled with this field depends on x, y, z or t
};

te_expr* strain_compile (const char* text, struct strain_field* field, const char* component, const char* comp_name);
void strain_read (char* strain, struct strain_field* field, const char* component, const char* comp_name);
#pragma acc routine seq
void strain_at (const struct strain_field* field, _class_particle* _particle, double* tensor);
#pragma acc routine seq
double strain_along (const double* tensor, Coords u);
#pragma acc routine seq
double strain_cone_factor (double strain_k, double strain_trace, double q2_k2);
void strain_free (struct strain_field* field);

#endif
