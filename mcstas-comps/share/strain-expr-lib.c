/*******************************************************************************
*
*  McStas, neutron ray-tracing package
*
* Library: share/strain-expr-lib.c
*
* Strain tensor from tinyexpr expressions; see strain-expr-lib.h.
*
*******************************************************************************/

#ifndef STRAIN_EXPR_LIB_C
#define STRAIN_EXPR_LIB_C

// Compiles an expression of field->point, returns NULL for a constant 0
te_expr*
strain_compile (const char* text, struct strain_field* field, const char* component, const char* comp_name) {
  const char* names[4] = { "x", "y", "z", "t" };
  double* addresses[4] = { field->point, field->point + 1, field->point + 2, field->point + 3 };
  int err;
  int depends = 0;

  te_expr* compiled = te_compile_vars (text, names, addresses, 4, -1, &err);
  if (!compiled) {
    fprintf (stderr, "%s: %s: failed to parse strain expression \"%s\" (tinyexpr error near character %d)\n", component, comp_name, text, err);
    exit (-1);
  }
  for (int i_var = 0; i_var < 4; i_var++) {
    depends |= te_depends_on (text, names, addresses, 4, i_var);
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

// Fills field->tensor at the position and time of _particle
void
strain_at (struct strain_field* field, _class_particle* _particle) {
  field->point[0] = _particle->x;
  field->point[1] = _particle->y;
  field->point[2] = _particle->z;
  field->point[3] = _particle->t;
  for (int i_component = 0; i_component < 6; i_component++) {
    field->tensor[i_component] = field->expr[i_component] ? te_eval (field->expr[i_component]) : 0;
  }
}

// u^T tensor u for the unit vector u
double
strain_along (double* tensor, Coords u) {
  return u.x * u.x * tensor[0] + u.y * u.y * tensor[1] + u.z * u.z * tensor[2] + 2 * (u.x * u.y * tensor[3] + u.x * u.z * tensor[4] + u.y * u.z * tensor[5]);
}

void
strain_free (struct strain_field* field) {
  for (int i_component = 0; i_component < 6; i_component++) {
    te_free (field->expr[i_component]);
  }
}

#endif
