/*******************************************************************************
*
*  McStas, neutron ray-tracing package
*
* Library: share/strain-expr-lib.c
*
* Strain tensor from tinyexpr expressions or a grid; see strain-expr-lib.h.
*
*******************************************************************************/

#ifndef STRAIN_EXPR_LIB_C
#define STRAIN_EXPR_LIB_C

// Compiles an expression of x, y, z, t, returns NULL for a constant 0. Evaluate it with te_eval_values
te_expr*
strain_compile (const char* text, struct strain_field* field, const char* component, const char* comp_name) {
  const char* names[4] = { "x", "y", "z", "t" };
  int err;
  int depends = 0;

  te_expr* compiled = te_compile_vars (text, names, NULL, 4, -1, &err);
  if (!compiled) {
    fprintf (stderr, "%s: %s: failed to parse strain expression \"%s\" (tinyexpr error near character %d)\n", component, comp_name, text, err);
    exit (-1);
  }
  for (int i_var = 0; i_var < 4; i_var++) {
    depends |= te_depends_on (text, names, NULL, 4, i_var);
  }
  if (!depends && te_eval (compiled) == 0) {
    te_free (compiled);
    return NULL;
  }
  field->uses_point |= depends;
  return compiled;
}

// Text of the file, with comments and line breaks replaced by semicolons
static char*
strain_file_text (char* file, const char* component, const char* comp_name) {
  FILE* handle = Open_File (file, "r", NULL);
  if (!handle) {
    fprintf (stderr, "%s: %s: strain \"%s\" is neither a readable file nor six expressions separated by semicolons\n", component, comp_name, file);
    exit (-1);
  }
  size_t size = 0;
  size_t capacity = 1024;
  char* text = (char*)malloc (capacity);
  int in_comment = 0;
  int c;
  while (text && (c = fgetc (handle)) != EOF) {
    if (c == '\n' || c == '\r') {
      in_comment = 0;
      c = ';';
    } else if (c == '#') {
      in_comment = 1;
    }
    if (in_comment) {
      continue;
    }
    if (size + 1 == capacity) {
      capacity *= 2;
      char* larger = (char*)realloc (text, capacity);
      if (!larger) {
        free (text);
      }
      text = larger;
    }
    if (text) {
      text[size++] = c;
    }
  }
  fclose (handle);
  if (!text) {
    fprintf (stderr, "%s: %s: could not allocate the text of strain file %s\n", component, comp_name, file);
    exit (-1);
  }
  text[size] = '\0';
  return text;
}

// Reads the 9 numbers of a grid node from line, returns 0 if line up to the next semicolon is anything else
static int
strain_grid_row (char* line, double* row) {
  char* end = line + strcspn (line, ";");
  for (int i_column = 0; i_column < 9; i_column++) {
    char* next;
    line += strspn (line, " \t,");
    row[i_column] = line < end ? strtod (line, &next) : NAN;
    if (line >= end || next == line || next > end || !isfinite (row[i_column])) {
      return 0;
    }
    line = next;
  }
  return line + strspn (line, " \t,") == end;
}

static int
strain_compare (const void* a, const void* b) {
  double difference = *(const double*)a - *(const double*)b;
  return (difference > 0) - (difference < 0);
}

// Fills the grid of field from the text of a grid file
static void
strain_read_grid (char* text, struct strain_field* field, char* file, const char* component, const char* comp_name) {
  size_t max_rows = 1;
  long n_rows = 0;

  for (char* c = text; *c; c++) {
    max_rows += *c == ';';
  }
  double* rows = (double*)malloc (max_rows * 9 * sizeof (double));
  for (int i_axis = 0; i_axis < 3; i_axis++) {
    field->axis[i_axis] = (double*)malloc (max_rows * sizeof (double));
  }
  if (!rows || !field->axis[0] || !field->axis[1] || !field->axis[2]) {
    fprintf (stderr, "%s: %s: could not allocate the grid of strain file %s\n", component, comp_name, file);
    exit (-1);
  }
  for (char* line = text; line; line = strchr (line, ';') ? strchr (line, ';') + 1 : NULL) {
    int length = strcspn (line, ";");
    if (strspn (line, " \t") >= length) {
      continue;
    }
    if (!strain_grid_row (line, rows + 9 * n_rows)) {
      fprintf (stderr, "%s: %s: strain file %s: \"%.*s\" is not the 9 numbers x y z e_xx e_yy e_zz e_xy e_xz e_yz\n", component, comp_name, file, length, line);
      exit (-1);
    }
    n_rows++;
  }

  double n_nodes = 1;
  for (int i_axis = 0; i_axis < 3; i_axis++) {
    double* axis = field->axis[i_axis];
    int n = 0;
    for (long i_row = 0; i_row < n_rows; i_row++) {
      axis[i_row] = rows[9 * i_row + i_axis];
    }
    qsort (axis, n_rows, sizeof (double), strain_compare);
    for (long i_row = 0; i_row < n_rows; i_row++) {
      if (n == 0 || axis[i_row] != axis[n - 1]) {
        axis[n++] = axis[i_row];
      }
    }
    field->n_axis[i_axis] = n;
    n_nodes *= n;
  }
  if (n_nodes != n_rows) {
    fprintf (stderr, "%s: %s: strain file %s has %ld nodes, a grid of its %d x, %d y and %d z values has %g\n", component, comp_name, file, n_rows,
             field->n_axis[0], field->n_axis[1], field->n_axis[2], n_nodes);
    exit (-1);
  }

  field->grid = (double*)malloc (n_rows * 6 * sizeof (double));
  char* filled = (char*)calloc (n_rows, 1);
  if (!field->grid || !filled) {
    fprintf (stderr, "%s: %s: could not allocate the grid of strain file %s\n", component, comp_name, file);
    exit (-1);
  }
  for (long i_row = 0; i_row < n_rows; i_row++) {
    double* row = rows + 9 * i_row;
    long node = 0;
    for (int i_axis = 0; i_axis < 3; i_axis++) {
      double* value = (double*)bsearch (row + i_axis, field->axis[i_axis], field->n_axis[i_axis], sizeof (double), strain_compare);
      node = node * field->n_axis[i_axis] + (value - field->axis[i_axis]);
    }
    if (filled[node]) {
      fprintf (stderr, "%s: %s: strain file %s has the node %g %g %g twice\n", component, comp_name, file, row[0], row[1], row[2]);
      exit (-1);
    }
    filled[node] = 1;
    memcpy (field->grid + 6 * node, row + 3, 6 * sizeof (double));
  }
  free (filled);
  free (rows);
  field->has_strain = 1;
  field->uses_point = 1;
}

// Fills field from the strain string of a component
void
strain_read (char* strain, struct strain_field* field, const char* component, const char* comp_name) {
  int n_read = 0;

  memset (field, 0, sizeof (struct strain_field));
  if (!strain || !strcmp (strain, "")) {
    return;
  }
  int is_file = !strchr (strain, ';');
  char* text = is_file ? strain_file_text (strain, component, comp_name) : strain;
  if (is_file) {
    double row[9];
    if (strain_grid_row (text + strspn (text, "; \t"), row)) {
      strain_read_grid (text, field, strain, component, comp_name);
      free (text);
      return;
    }
  }
  for (char* start = text; start;) {
    char* end = strchr (start, ';');
    size_t length = end ? (size_t)(end - start) : strlen (start);
    // blank entries are the empty lines of a file and a trailing semicolon
    if (strspn (start, " \t") < length) {
      char* expression = (char*)malloc (length + 1);
      if (!expression) {
        fprintf (stderr, "%s: %s: could not allocate a strain expression\n", component, comp_name);
        exit (-1);
      }
      memcpy (expression, start, length);
      expression[length] = '\0';
      te_expr* compiled = strain_compile (expression, field, component, comp_name);
      if (n_read < 6) {
        field->expr[n_read] = compiled;
        field->has_strain |= compiled != NULL;
      } else {
        te_free (compiled);
      }
      n_read++;
      free (expression);
    } else if (!is_file && end) {
      fprintf (stderr, "%s: %s: strain \"%s\" has an empty component, write 0\n", component, comp_name, strain);
      exit (-1);
    }
    start = end ? end + 1 : NULL;
  }
  if (is_file) {
    free (text);
  }
  if (n_read != 6) {
    fprintf (stderr, "%s: %s: strain \"%s\" has %d expressions, it must have the six e_xx; e_yy; e_zz; e_xy; e_xz; e_yz\n", component, comp_name, strain, n_read);
    exit (-1);
  }
}

// Fills tensor with the trilinear interpolation of the grid at point
#pragma acc routine seq
static void
strain_interpolate (const struct strain_field* field, const double* point, double* tensor) {
  int low[3];
  double fraction[3];

  for (int i_axis = 0; i_axis < 3; i_axis++) {
    double* axis = field->axis[i_axis];
    int i_low = 0;
    int i_high = field->n_axis[i_axis] - 1;
    double position = fmin (fmax (point[i_axis], axis[0]), axis[i_high]);
    while (i_high - i_low > 1) {
      int i_mid = (i_low + i_high) / 2;
      if (axis[i_mid] <= position) {
        i_low = i_mid;
      } else {
        i_high = i_mid;
      }
    }
    low[i_axis] = i_low;
    fraction[i_axis] = i_high > i_low ? (position - axis[i_low]) / (axis[i_high] - axis[i_low]) : 0;
  }
  for (int i_component = 0; i_component < 6; i_component++) {
    tensor[i_component] = 0;
  }
  for (int corner = 0; corner < 8; corner++) {
    long node = 0;
    double weight = 1;
    for (int i_axis = 0; i_axis < 3; i_axis++) {
      int upper = (corner >> i_axis) & 1;
      node = node * field->n_axis[i_axis] + low[i_axis] + upper;
      weight *= upper ? fraction[i_axis] : 1 - fraction[i_axis];
    }
    // corners of weight 0 can be outside the grid
    if (weight > 0) {
      for (int i_component = 0; i_component < 6; i_component++) {
        tensor[i_component] += weight * field->grid[6 * node + i_component];
      }
    }
  }
}

// Fills the 6 values of tensor at the position and time of _particle
#pragma acc routine seq
void
strain_at (const struct strain_field* field, _class_particle* _particle, double* tensor) {
  double point[4] = { _particle->x, _particle->y, _particle->z, _particle->t };
  if (field->grid) {
    strain_interpolate (field, point, tensor);
    return;
  }
  for (int i_component = 0; i_component < 6; i_component++) {
    tensor[i_component] = field->expr[i_component] ? te_eval_values (field->expr[i_component], point) : 0;
  }
}

// u^T tensor u for the unit vector u
#pragma acc routine seq
double
strain_along (const double* tensor, Coords u) {
  return u.x * u.x * tensor[0] + u.y * u.y * tensor[1] + u.z * u.z * tensor[2] + 2 * (u.x * u.y * tensor[3] + u.x * u.z * tensor[4] + u.y * u.z * tensor[5]);
}

// Change of the density of grains at the Bragg condition with the strain, averaged around the Debye-Scherrer cone, to first
// order in the strain. The cross section of a reflection of scattering vector q is multiplied by it and by 1 + strain_k,
// with strain_k the strain along ki and q2_k2 = (q / |ki|)^2 = 4 sin^2 theta
#pragma acc routine seq
double
strain_cone_factor (double strain_k, double strain_trace, double q2_k2) {
  double strain_perp = 0.5 * (strain_trace - strain_k); // mean strain perpendicular to ki
  return 1 - q2_k2 * (strain_k - strain_perp);
}

void
strain_free (struct strain_field* field) {
  free (field->grid);
  for (int i_axis = 0; i_axis < 3; i_axis++) {
    free (field->axis[i_axis]);
  }
  for (int i_component = 0; i_component < 6; i_component++) {
    te_free (field->expr[i_component]);
  }
}

#endif
