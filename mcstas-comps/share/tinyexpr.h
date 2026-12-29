// SPDX-License-Identifier: Zlib
/*
 * TINYEXPR - Tiny recursive descent parser and evaluation engine in C
 *
 * Copyright (c) 2015-2020 Lewis Van Winkle
 *
 * http://CodePlea.com
 *
 * This software is provided 'as-is', without any express or implied
 * warranty. In no event will the authors be held liable for any damages
 * arising from the use of this software.
 *
 * Permission is granted to anyone to use this software for any purpose,
 * including commercial applications, and to alter it and redistribute it
 * freely, subject to the following restrictions:
 *
 * 1. The origin of this software must not be misrepresented; you must not
 * claim that you wrote the original software. If you use this software
 * in a product, an acknowledgement in the product documentation would be
 * appreciated but is not required.
 * 2. Altered source versions must be plainly marked as such, and must not be
 * misrepresented as being the original software.
 * 3. This notice may not be removed or altered from any source distribution.
 */

#ifndef TINYEXPR_H
#define TINYEXPR_H


#ifdef __cplusplus
extern "C" {
#endif



/* Maximum number of operations (nodes) in one expression. Override with e.g.
 * DEPENDENCY "-DTE_MAX_OPS=512". */
#ifndef TE_MAX_OPS
#define TE_MAX_OPS 128
#endif

/* One operation: op code, child node indices and a constant or bound variable.
 * args[0] of a variable is its index in the variables of te_compile. */
typedef struct te_node {
    int op;
    int nargs;
    int args[4];
    double value;
    const double *bound;
} te_node;

/* Nodes are stored children before parents; the last node is the root. */
typedef struct te_expr {
    int n;
    te_node nodes[TE_MAX_OPS];
} te_expr;


enum {
    TE_VARIABLE = 0
};

/* Only TE_VARIABLE entries are supported; address points to a double. */
typedef struct te_variable {
    const char *name;
    const void *address;
    int type;
    void *context;
} te_variable;



/* Parses the input expression, evaluates it, and frees it. */
/* Returns NaN on error. */
double te_interp(const char *expression, int *error);

/* Parses the input expression and binds variables. */
/* Returns NULL on error. */
te_expr *te_compile(const char *expression, const te_variable *variables, int var_count, int *error);

/* Evaluates the expression. */
double te_eval(const te_expr *n);

/* Evaluates the expression with values[i] for variable i of te_compile, in place of the
 * bound addresses. Only reads n, so particles on a GPU can share one expression. */
double te_eval_values(const te_expr *n, const double *values);

/* Prints debugging information on the syntax tree. */
void te_print(const te_expr *n);

/* Frees the expression. */
/* This is safe to call on NULL pointers. */
void te_free(te_expr *n);

/* Parses the input expression with the var_count variables names[i] bound to addresses[i],
 * leaving out variable skip (-1 for none). addresses may be NULL for use with te_eval_values. */
/* Returns NULL on error, with the position of the error in *error. */
te_expr *te_compile_vars(const char *expression, const char *const *names, double *const *addresses, int var_count, int skip, int *error);

/* Returns 1 if the input expression, which compiles with the var_count variables names[i]
 * bound to addresses[i], needs variable var, i.e. does not compile without it. */
int te_depends_on(const char *expression, const char *const *names, double *const *addresses, int var_count, int var);


#ifdef __cplusplus
}
#endif

#endif /*TINYEXPR_H*/
