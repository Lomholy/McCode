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

#ifndef TINYEXPR_C
#define TINYEXPR_C
// THIS VERSION OF TINYEXPR HAS BEEN MODIFIED TO BETTER SUIT THE NEEDS 
// OF THE MCSTAS SOFTWARE PACKAGE


/* COMPILE TIME OPTIONS */

/* Exponentiation associativity:
For a^b^c = (a^b)^c and -a^b = (-a)^b do nothing.
For a^b^c = a^(b^c) and -a^b = -(a^b) uncomment the next line.*/
#define TE_POW_FROM_RIGHT 

/* Logarithms
For log = base 10 log do nothing
For log = natural log uncomment the next line. */
/* #define TE_NAT_LOG */

// #include "tinyexpr.h"
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdio.h>
#include <ctype.h>
#include <limits.h>

#ifndef NAN
#define NAN (0.0/0.0)
#endif

#ifndef INFINITY
#define INFINITY (1.0/0.0)
#endif


/* Operation codes of the expression nodes. */
enum {
    TE_OP_CONST, TE_OP_VAR,
    TE_OP_NEG, TE_OP_ADD, TE_OP_SUB, TE_OP_MUL, TE_OP_DIV, TE_OP_POW, TE_OP_FMOD, TE_OP_COMMA,
    TE_OP_ABS, TE_OP_ACOS, TE_OP_ASIN, TE_OP_ATAN, TE_OP_ATAN2, TE_OP_CEIL, TE_OP_COS, TE_OP_COSH,
    TE_OP_E, TE_OP_EXP, TE_OP_FAC, TE_OP_FLOOR, TE_OP_GAUSS, TE_OP_HVS, TE_OP_LN, TE_OP_LOG,
    TE_OP_LOG10, TE_OP_NCR, TE_OP_NPR, TE_OP_PI, TE_OP_SIN, TE_OP_SINH, TE_OP_SQRT, TE_OP_TAN,
    TE_OP_TANH, TE_OP_POWI
};

enum {
    TOK_NULL, TOK_ERROR, TOK_END, TOK_SEP,
    TOK_OPEN, TOK_CLOSE, TOK_NUMBER, TOK_VARIABLE, TOK_INFIX, TOK_FUNCTION
};


typedef struct state {
    const char *start;
    const char *next;
    int type;
    int op;
    int arity;
    double value;
    const double *bound;

    const te_variable *lookup;
    int lookup_len;

    te_expr *buf;
    int overflow;
} state;


#pragma acc routine seq
static double fac(double a) {/* simplest version of fac */
    if (a < 0.0)
        return NAN;
    if (a > UINT_MAX)
        return INFINITY;
    unsigned int ua = (unsigned int)(a);
    unsigned long int result = 1, i;
    for (i = 1; i <= ua; i++) {
        if (i > ULONG_MAX / result)
            return INFINITY;
        result *= i;
    }
    return (double)result;
}
#pragma acc routine seq
static double ncr(double n, double r) {
    if (n < 0.0 || r < 0.0 || n < r) return NAN;
    if (n > UINT_MAX || r > UINT_MAX) return INFINITY;
    unsigned long int un = (unsigned int)(n), ur = (unsigned int)(r), i;
    unsigned long int result = 1;
    if (ur > un / 2) ur = un - ur;
    for (i = 1; i <= ur; i++) {
        if (result > ULONG_MAX / (un - ur + i))
            return INFINITY;
        result *= un - ur + i;
        result /= i;
    }
    return result;
}
#pragma acc routine seq
static double npr(double n, double r) {return ncr(n, r) * fac(r);}
#pragma acc routine seq
static double hvs(double x, double t, double a, double b) {
    if (x>t){
      return a;
    }
    return b;
}
#pragma acc routine seq
static double gauss(double A, double sig, double x){
  double inv_sqrt_2pi = 0.3989422804;
  double result = A * inv_sqrt_2pi / sig * exp(-0.5 * (x * x) / (sig * sig));
  return result;
}


typedef struct te_builtin {
    const char *name;
    int op;
    int arity;
} te_builtin;

static const te_builtin functions[] = {
    /* must be in alphabetical order */
    {"abs", TE_OP_ABS, 1},
    {"acos", TE_OP_ACOS, 1},
    {"asin", TE_OP_ASIN, 1},
    {"atan", TE_OP_ATAN, 1},
    {"atan2", TE_OP_ATAN2, 2},
    {"ceil", TE_OP_CEIL, 1},
    {"cos", TE_OP_COS, 1},
    {"cosh", TE_OP_COSH, 1},
    {"e", TE_OP_E, 0},
    {"exp", TE_OP_EXP, 1},
    {"fac", TE_OP_FAC, 1},
    {"floor", TE_OP_FLOOR, 1},
    {"gauss", TE_OP_GAUSS, 3},
    {"hvs", TE_OP_HVS, 4},
    {"ln", TE_OP_LN, 1},
    {"log", TE_OP_LOG, 1},
    {"log10", TE_OP_LOG10, 1},
    {"ncr", TE_OP_NCR, 2},
    {"npr", TE_OP_NPR, 2},
    {"pi", TE_OP_PI, 0},
    {"pow", TE_OP_POW, 2},
    {"sin", TE_OP_SIN, 1},
    {"sinh", TE_OP_SINH, 1},
    {"sqrt", TE_OP_SQRT, 1},
    {"tan", TE_OP_TAN, 1},
    {"tanh", TE_OP_TANH, 1},
    {0, 0, 0}
};

static const te_builtin *find_builtin(const char *name, int len) {
    int imin = 0;
    int imax = sizeof(functions) / sizeof(te_builtin) - 2;

    /*Binary search.*/
    while (imax >= imin) {
        const int i = (imin + ((imax-imin)/2));
        int c = strncmp(name, functions[i].name, len);
        if (!c) c = '\0' - functions[i].name[len];
        if (c == 0) {
            return functions + i;
        } else if (c > 0) {
            imin = i + 1;
        } else {
            imax = i - 1;
        }
    }

    return 0;
}

static const te_variable *find_lookup(const state *s, const char *name, int len) {
    int iters;
    const te_variable *var;
    if (!s->lookup) return 0;

    for (var = s->lookup, iters = s->lookup_len; iters; ++var, --iters) {
        if (strncmp(name, var->name, len) == 0 && var->name[len] == '\0') {
            return var;
        }
    }
    return 0;
}


/* Appends a node to the parse buffer; returns its index, or -1 when the buffer is full. */
static int new_node(state *s, int op, int nargs, int a0, int a1) {
    if (s->buf->n >= TE_MAX_OPS) {
        s->overflow = 1;
        return -1;
    }
    te_node *nd = &s->buf->nodes[s->buf->n];
    memset(nd, 0, sizeof(te_node));
    nd->op = op;
    nd->nargs = nargs;
    nd->args[0] = a0;
    nd->args[1] = a1;
    return s->buf->n++;
}

#define NODE(i) (s->buf->nodes[(i)])
#define CHECK(i) if ((i) < 0) return -1


void next_token(state *s) {
    s->type = TOK_NULL;

    do {

        if (!*s->next){
            s->type = TOK_END;
            return;
        }

        /* Try reading a number. */
        if ((s->next[0] >= '0' && s->next[0] <= '9') || s->next[0] == '.') {
            s->value = strtod(s->next, (char**)&s->next);
            s->type = TOK_NUMBER;
        } else {
            /* Look for a variable or builtin function call. */
            if (isalpha(s->next[0])) {
                const char *start;
                start = s->next;
                while (isalpha(s->next[0]) || isdigit(s->next[0]) || (s->next[0] == '_')) s->next++;

                const te_variable *var = find_lookup(s, start, s->next - start);
                const te_builtin *fn = var ? 0 : find_builtin(start, s->next - start);

                if (var && var->type == TE_VARIABLE) {
                    s->type = TOK_VARIABLE;
                    s->bound = var->address;
                    s->op = var - s->lookup;
                } else if (fn) {
                    s->type = TOK_FUNCTION;
                    s->op = fn->op;
                    s->arity = fn->arity;
                } else {
                    s->type = TOK_ERROR;
                }

            } else {
                /* Look for an operator or special character. */
                switch (s->next++[0]) {
                    case '+': s->type = TOK_INFIX; s->op = TE_OP_ADD; break;
                    case '-': s->type = TOK_INFIX; s->op = TE_OP_SUB; break;
                    case '*': s->type = TOK_INFIX; s->op = TE_OP_MUL; break;
                    case '/': s->type = TOK_INFIX; s->op = TE_OP_DIV; break;
                    case '^': s->type = TOK_INFIX; s->op = TE_OP_POW; break;
                    case '%': s->type = TOK_INFIX; s->op = TE_OP_FMOD; break;
                    case '(': s->type = TOK_OPEN; break;
                    case ')': s->type = TOK_CLOSE; break;
                    case ',': s->type = TOK_SEP; break;
                    case ' ': case '\t': case '\n': case '\r': break;
                    default: s->type = TOK_ERROR; break;
                }
            }
        }
    } while (s->type == TOK_NULL);
}


static int list(state *s);
static int expr(state *s);
static int power(state *s);

static int base(state *s) {
    /* <base>      =    <constant> | <variable> | <function-0> {"(" ")"} | <function-1> <power> | <function-X> "(" <expr> {"," <expr>} ")" | "(" <list> ")" */
    int ret, arity, op;

    switch (s->type) {
        case TOK_NUMBER:
            ret = new_node(s, TE_OP_CONST, 0, 0, 0);
            CHECK(ret);

            NODE(ret).value = s->value;
            next_token(s);
            break;

        case TOK_VARIABLE:
            ret = new_node(s, TE_OP_VAR, 0, s->op, 0);
            CHECK(ret);

            NODE(ret).bound = s->bound;
            next_token(s);
            break;

        case TOK_FUNCTION:
            arity = s->arity;
            op = s->op;
            ret = new_node(s, op, arity, 0, 0);
            CHECK(ret);
            next_token(s);

            if (arity == 0) {
                if (s->type == TOK_OPEN) {
                    next_token(s);
                    if (s->type != TOK_CLOSE) {
                        s->type = TOK_ERROR;
                    } else {
                        next_token(s);
                    }
                }
            } else if (arity == 1) {
                int a = power(s);
                CHECK(a);
                NODE(ret).args[0] = a;
            } else if (s->type != TOK_OPEN) {
                s->type = TOK_ERROR;
            } else {
                int i;
                for(i = 0; i < arity; i++) {
                    next_token(s);
                    int a = expr(s);
                    CHECK(a);
                    NODE(ret).args[i] = a;

                    if(s->type != TOK_SEP) {
                        break;
                    }
                }
                if(s->type != TOK_CLOSE || i != arity - 1) {
                    s->type = TOK_ERROR;
                } else {
                    next_token(s);
                }
            }
            break;

        case TOK_OPEN:
            next_token(s);
            ret = list(s);
            CHECK(ret);

            if (s->type != TOK_CLOSE) {
                s->type = TOK_ERROR;
            } else {
                next_token(s);
            }
            break;

        default:
            ret = new_node(s, TE_OP_CONST, 0, 0, 0);
            CHECK(ret);

            s->type = TOK_ERROR;
            NODE(ret).value = NAN;
            break;
    }

    return ret;
}


static int power(state *s) {
    /* <power>     =    {("-" | "+")} <base> */
    int sign = 1;
    while (s->type == TOK_INFIX && (s->op == TE_OP_ADD || s->op == TE_OP_SUB)) {
        if (s->op == TE_OP_SUB) sign = -sign;
        next_token(s);
    }

    int ret = base(s);
    CHECK(ret);

    if (sign == -1) {
        ret = new_node(s, TE_OP_NEG, 1, ret, 0);
    }

    return ret;
}

#ifdef TE_POW_FROM_RIGHT
static int factor(state *s) {
    /* <factor>    =    <power> {"^" <power>} */
    int ret = power(s);
    CHECK(ret);

    int neg = 0;

    if (NODE(ret).op == TE_OP_NEG) {
        ret = NODE(ret).args[0];
        neg = 1;
    }

    int insertion = -1;

    while (s->type == TOK_INFIX && s->op == TE_OP_POW) {
        next_token(s);
        int p = power(s);
        CHECK(p);

        if (insertion >= 0) {
            /* Make exponentiation go right-to-left. */
            int insert = new_node(s, TE_OP_POW, 2, NODE(insertion).args[1], p);
            CHECK(insert);

            NODE(insertion).args[1] = insert;
            insertion = insert;
        } else {
            ret = new_node(s, TE_OP_POW, 2, ret, p);
            CHECK(ret);

            insertion = ret;
        }
    }

    if (neg) {
        ret = new_node(s, TE_OP_NEG, 1, ret, 0);
    }

    return ret;
}
#else
static int factor(state *s) {
    /* <factor>    =    <power> {"^" <power>} */
    int ret = power(s);
    CHECK(ret);

    while (s->type == TOK_INFIX && s->op == TE_OP_POW) {
        next_token(s);
        int p = power(s);
        CHECK(p);

        ret = new_node(s, TE_OP_POW, 2, ret, p);
        CHECK(ret);
    }

    return ret;
}
#endif



static int term(state *s) {
    /* <term>      =    <factor> {("*" | "/" | "%") <factor>} */
    int ret = factor(s);
    CHECK(ret);

    while (s->type == TOK_INFIX && (s->op == TE_OP_MUL || s->op == TE_OP_DIV || s->op == TE_OP_FMOD)) {
        int op = s->op;
        next_token(s);
        int f = factor(s);
        CHECK(f);

        ret = new_node(s, op, 2, ret, f);
        CHECK(ret);
    }

    return ret;
}


static int expr(state *s) {
    /* <expr>      =    <term> {("+" | "-") <term>} */
    int ret = term(s);
    CHECK(ret);

    while (s->type == TOK_INFIX && (s->op == TE_OP_ADD || s->op == TE_OP_SUB)) {
        int op = s->op;
        next_token(s);
        int te = term(s);
        CHECK(te);

        ret = new_node(s, op, 2, ret, te);
        CHECK(ret);
    }

    return ret;
}


static int list(state *s) {
    /* <list>      =    <expr> {"," <expr>} */
    int ret = expr(s);
    CHECK(ret);

    while (s->type == TOK_SEP) {
        next_token(s);
        int e = expr(s);
        CHECK(e);

        ret = new_node(s, TE_OP_COMMA, 2, ret, e);
        CHECK(ret);
    }

    return ret;
}

#undef NODE
#undef CHECK


#pragma acc routine seq
double te_eval_values(const te_expr *n, const double *values) {
    double v[TE_MAX_OPS];
    int i;
    if (!n || n->n < 1) return NAN;

    for (i = 0; i < n->n; i++) {
        const te_node *nd = &n->nodes[i];
        const int *a = nd->args;
        switch (nd->op) {
            case TE_OP_CONST: v[i] = nd->value; break;
            case TE_OP_VAR:
                if (values) v[i] = values[a[0]];
                else v[i] = nd->bound ? *nd->bound : NAN;
                break;
            case TE_OP_NEG: v[i] = -v[a[0]]; break;
            case TE_OP_ADD: v[i] = v[a[0]] + v[a[1]]; break;
            case TE_OP_SUB: v[i] = v[a[0]] - v[a[1]]; break;
            case TE_OP_MUL: v[i] = v[a[0]] * v[a[1]]; break;
            case TE_OP_DIV: v[i] = v[a[0]] / v[a[1]]; break;
            case TE_OP_POW: v[i] = pow(v[a[0]], v[a[1]]); break;
            case TE_OP_POWI: {
                // base^value for an integer value >= 2, by repeated squaring
                double b = v[a[0]], r = 1;
                int e = (int)nd->value;
                for (;;) {
                    if (e & 1) r *= b;
                    e >>= 1;
                    if (!e) break;
                    b *= b;
                }
                v[i] = r;
                break;
            }
            case TE_OP_FMOD: v[i] = fmod(v[a[0]], v[a[1]]); break;
            case TE_OP_COMMA: v[i] = v[a[1]]; break;
            case TE_OP_ABS: v[i] = fabs(v[a[0]]); break;
            case TE_OP_ACOS: v[i] = acos(v[a[0]]); break;
            case TE_OP_ASIN: v[i] = asin(v[a[0]]); break;
            case TE_OP_ATAN: v[i] = atan(v[a[0]]); break;
            case TE_OP_ATAN2: v[i] = atan2(v[a[0]], v[a[1]]); break;
            case TE_OP_CEIL: v[i] = ceil(v[a[0]]); break;
            case TE_OP_COS: v[i] = cos(v[a[0]]); break;
            case TE_OP_COSH: v[i] = cosh(v[a[0]]); break;
            case TE_OP_E: v[i] = 2.71828182845904523536; break;
            case TE_OP_EXP: v[i] = exp(v[a[0]]); break;
            case TE_OP_FAC: v[i] = fac(v[a[0]]); break;
            case TE_OP_FLOOR: v[i] = floor(v[a[0]]); break;
            case TE_OP_GAUSS: v[i] = gauss(v[a[0]], v[a[1]], v[a[2]]); break;
            case TE_OP_HVS: v[i] = hvs(v[a[0]], v[a[1]], v[a[2]], v[a[3]]); break;
            case TE_OP_LN: v[i] = log(v[a[0]]); break;
#ifdef TE_NAT_LOG
            case TE_OP_LOG: v[i] = log(v[a[0]]); break;
#else
            case TE_OP_LOG: v[i] = log10(v[a[0]]); break;
#endif
            case TE_OP_LOG10: v[i] = log10(v[a[0]]); break;
            case TE_OP_NCR: v[i] = ncr(v[a[0]], v[a[1]]); break;
            case TE_OP_NPR: v[i] = npr(v[a[0]], v[a[1]]); break;
            case TE_OP_PI: v[i] = 3.14159265358979323846; break;
            case TE_OP_SIN: v[i] = sin(v[a[0]]); break;
            case TE_OP_SINH: v[i] = sinh(v[a[0]]); break;
            case TE_OP_SQRT: v[i] = sqrt(v[a[0]]); break;
            case TE_OP_TAN: v[i] = tan(v[a[0]]); break;
            case TE_OP_TANH: v[i] = tanh(v[a[0]]); break;
            default: v[i] = NAN; break;
        }
    }
    return v[n->n - 1];
}


#pragma acc routine seq
double te_eval(const te_expr *n) {
    return te_eval_values(n, NULL);
}


/* Copies the tree rooted at node i of src into dst, children before parents. */
static int compact(const te_expr *src, int i, te_expr *dst) {
    te_node nd = src->nodes[i];
    int k;
    for (k = 0; k < nd.nargs; k++) nd.args[k] = compact(src, nd.args[k], dst);
    dst->nodes[dst->n] = nd;
    return dst->n++;
}


/* Folds every operation of the compacted expression e whose arguments are all
 * constants into a constant, by evaluating e up to and including that node, and
 * turns powers with a constant integer exponent from 2 to 16 into multiplications. */
static void optimize(te_expr *e) {
    int i, k, known, n = e->n;
    for (i = 0; i < n; i++) {
        te_node *nd = &e->nodes[i];
        if (nd->op == TE_OP_CONST || nd->op == TE_OP_VAR) continue;
        known = 1;
        for (k = 0; k < nd->nargs; k++)
            if (e->nodes[nd->args[k]].op != TE_OP_CONST) known = 0;
        if (known) {
            e->n = i + 1;
            nd->value = te_eval(e);
            e->n = n;
            nd->op = TE_OP_CONST;
            nd->nargs = 0;
        } else if (nd->op == TE_OP_POW && e->nodes[nd->args[1]].op == TE_OP_CONST) {
            double p = e->nodes[nd->args[1]].value;
            if (p >= 2 && p <= 16 && p == floor(p)) {
                nd->op = TE_OP_POWI;
                nd->nargs = 1;
                nd->value = p;
            }
        }
    }
}


te_expr *te_compile(const char *expression, const te_variable *variables, int var_count, int *error) {
    state s;
    s.start = s.next = expression;
    s.lookup = variables;
    s.lookup_len = var_count;
    s.overflow = 0;
    s.buf = malloc(sizeof(te_expr));
    te_expr *out = malloc(sizeof(te_expr));
    if (!s.buf || !out) {
        free(s.buf);
        free(out);
        if (error) *error = -1;
        return NULL;
    }
    s.buf->n = 0;
    out->n = 0;

    next_token(&s);
    int root = list(&s);

    if (root < 0 || s.type != TOK_END) {
        if (s.overflow) {
            fprintf(stderr, "tinyexpr: expression \"%s\" needs more than TE_MAX_OPS=%d operations; "
                    "raise it with DEPENDENCY \"-DTE_MAX_OPS=<N>\"\n", expression, TE_MAX_OPS);
        }
        free(s.buf);
        free(out);
        if (error) {
            *error = (s.next - s.start);
            if (*error == 0) *error = 1;
        }
        return NULL;
    }

    compact(s.buf, root, out);
    optimize(out);
    s.buf->n = 0;
    compact(out, out->n - 1, s.buf);
    free(out);
    if (error) *error = 0;
    return s.buf;
}


void te_free(te_expr *n) {
    free(n);
}


double te_interp(const char *expression, int *error) {
    te_expr *n = te_compile(expression, 0, 0, error);

    double ret;
    if (n) {
        ret = te_eval(n);
        te_free(n);
    } else {
        ret = NAN;
    }
    return ret;
}

static void pn (const te_expr *n, int i, int depth) {
    const te_node *nd = &n->nodes[i];
    int k;
    printf("%*s", depth, "");

    switch(nd->op) {
    case TE_OP_CONST: printf("%f\n", nd->value); break;
    case TE_OP_VAR: printf("bound %p\n", (void*)nd->bound); break;
    default:
         printf("op%d f%d", nd->op, nd->nargs);
         for(k = 0; k < nd->nargs; k++) {
             printf(" %d", nd->args[k]);
         }
         printf("\n");
         for(k = 0; k < nd->nargs; k++) {
             pn(n, nd->args[k], depth + 1);
         }
         break;
    }
}


void te_print(const te_expr *n) {
    pn(n, n->n - 1, 0);
}


te_expr *te_compile_vars(const char *expression, const char *const *names, double *const *addresses, int var_count, int skip, int *error) {
    te_variable *list = malloc(var_count * sizeof(te_variable));
    if (!list) {
        if (error) *error = -1;
        return 0;
    }
    int n = 0;
    for (int i = 0; i < var_count; i++) {
        if (i == skip) continue;
        list[n].name = names[i];
        list[n].address = addresses ? addresses[i] : NULL;
        list[n].type = TE_VARIABLE;
        list[n].context = 0;
        n++;
    }
    te_expr *out = te_compile(expression, list, n, error);
    free(list);
    return out;
}


int te_depends_on(const char *expression, const char *const *names, double *const *addresses, int var_count, int var) {
    int err;
    te_expr *e = te_compile_vars(expression, names, addresses, var_count, var, &err);
    if (!e) return 1;
    te_free(e);
    return 0;
}

#endif /*TINYEXPR_C*/
