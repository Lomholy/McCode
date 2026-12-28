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
* text file with the six expressions, separated by semicolons or line breaks, and
* comments from # to the end of the line. "" is no strain.
*
* Usage: %include "strain-expr-lib" in the SHARE section of the component.
*
*******************************************************************************/

%include "read_table-lib"
%include "tinyexpr"

#ifndef STRAIN_EXPR_LIB_H
#define STRAIN_EXPR_LIB_H

struct strain_field {
  te_expr* expr[6];  // expressions of e_xx, e_yy, e_zz, e_xy, e_xz, e_yz, NULL for 0
  double point[4];   // x, y, z, t bound in the expressions
  double tensor[6];  // strain at point
  int has_strain;    // 1 if any expr is not NULL
  int uses_point;    // 1 if any expression compiled with this field depends on x, y, z or t
};

te_expr* strain_compile (const char* text, struct strain_field* field, const char* component, const char* comp_name);
void strain_read (char* strain, struct strain_field* field, const char* component, const char* comp_name);
void strain_at (struct strain_field* field, _class_particle* _particle);
double strain_along (double* tensor, Coords u);
void strain_free (struct strain_field* field);

#endif
