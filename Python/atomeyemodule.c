// HQ XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
// HQ X
// HQ X   quippy: Python interface to QUIP atomistic simulation library
// HQ X
// HQ X   Copyright James Kermode 2010
// HQ X
// HQ X   These portions of the source code are released under the GNU General
// HQ X   Public License, version 2, http://www.gnu.org/copyleft/gpl.html
// HQ X
// HQ X   If you would like to license the source code under different terms,
// HQ X   please contact James Kermode, james.kermode@gmail.com
// HQ X
// HQ X   When using this software, please cite the following reference:
// HQ X
// HQ X   http://www.jrkermode.co.uk/quippy
// HQ X
// HQ XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX

#define NPY_NO_DEPRECATED_API NPY_1_7_API_VERSION
#include <Python.h>
#include <pthread.h>
#include <signal.h>

#include "numpy/arrayobject.h"

#include <atomeyelib.h>

static char atomeye_doc[] = 
"This module interfaces to AtomEye.";

static PyObject *on_click_atom_pyfunc = NULL;
static PyObject *on_advance_pyfunc = NULL;
static PyObject *on_close_pyfunc = NULL;
static PyObject *on_new_pyfunc = NULL;
static PyObject *on_redraw_pyfunc = NULL;

static int update_atoms_structure(int n_atom, PyObject *cell, PyObject *arrays, Atomeyelib_atoms *atoms);

static void on_click_atom(int mod_id, int iw, int atom)
{
  PyObject *arglist;
  PyGILState_STATE state;

  state = PyGILState_Ensure();
  if (on_click_atom_pyfunc != NULL) {
    arglist = Py_BuildValue("(i,i,i)", mod_id, iw, atom);       
    PyObject_CallObject(on_click_atom_pyfunc, arglist); 
    Py_DECREF(arglist);                               
  }
  PyGILState_Release(state);
}

static void on_close(int mod_id, int iw)
{
  PyObject *arglist;
  PyGILState_STATE state;

  state = PyGILState_Ensure();
  if (on_close_pyfunc != NULL) {
    arglist = Py_BuildValue("(i,i)", mod_id, iw);
    PyObject_CallObject(on_close_pyfunc, arglist);
    Py_DECREF(arglist);
  }
  PyGILState_Release(state);
}

static void on_advance(int mod_id, int iw, char *instr)
{
  PyObject *arglist;
  PyGILState_STATE state;

  state = PyGILState_Ensure();
  if (on_advance_pyfunc != NULL) {
    arglist = Py_BuildValue("(i,i,s)", mod_id, iw, instr);
    PyObject_CallObject(on_advance_pyfunc, arglist);
    Py_DECREF(arglist);                           
  }
  PyGILState_Release(state);
}

static void on_new(int mod_id, int iw)
{
  PyObject *arglist;
  PyGILState_STATE state;

  state = PyGILState_Ensure();
  if (on_new_pyfunc != NULL) {
    arglist = Py_BuildValue("(i,i)", mod_id, iw);
    PyObject_CallObject(on_new_pyfunc, arglist);
    Py_DECREF(arglist);                       
  }
  PyGILState_Release(state);
}

static int on_redraw(int mod_id, int iw, Atomeyelib_atoms *atoms)
{
  PyObject *arglist, *result;
  PyGILState_STATE state;
  int redraw, nat;
  char *mytitle;
  PyObject *cell, *arrays;

  redraw = 0;
  state = PyGILState_Ensure();
  if (on_redraw_pyfunc != NULL) {
    arglist = Py_BuildValue("(i,i)", mod_id, iw);
    result = PyObject_CallObject(on_redraw_pyfunc, arglist);
    Py_DECREF(arglist);                       

    if (result == NULL) {
      fprintf(stderr, "Exception occurred in on_redraw(mod_id=%d, iw=%d):\n", mod_id, iw);
      if (PyErr_Occurred()) PyErr_Print();
      PyGILState_Release(state);
      return 0;
    }

    if (!PyArg_ParseTuple(result, "isiOO", &redraw, &mytitle, &nat, &cell, &arrays)) {
      PyErr_PrintEx(0);
      Py_DECREF(result);
      PyGILState_Release(state);
      return 0;
    }
    strcpy(atoms->title, mytitle);
    if (!redraw) {
      // nothing to be done
      Py_DECREF(result);
      PyGILState_Release(state);
      return 0;
    }

    if (!update_atoms_structure(nat, cell, arrays, atoms)) {
      PyErr_PrintEx(0);
      Py_DECREF(result);
      PyGILState_Release(state);
      return 0;
    }
    Py_DECREF(result);
  }
  PyGILState_Release(state);
  return redraw;
}

/* Copy one numpy array into a malloc'ed Config_property.              */
/* Returns 1 if stored, 0 if skipped (unsupported dtype), -1 on error. */
static int copy_property(const char *key, PyObject *value, int n_atom, Config_property *p)
{
  PyArrayObject *arr = NULL, *conv = NULL;
  int kind, ncols, typenum;
  size_t nbytes;

  arr = (PyArrayObject *)PyArray_FROM_O(value);
  if (arr == NULL) return -1;

  if (PyArray_NDIM(arr) == 1) ncols = 1;
  else if (PyArray_NDIM(arr) == 2) ncols = (int)PyArray_DIM(arr, 1);
  else { Py_DECREF(arr); return 0; }

  if (PyArray_DIM(arr, 0) != n_atom) {
    PyErr_Format(PyExc_ValueError, "Array \"%s\" must have first dimension n_atom (%d)", key, n_atom);
    Py_DECREF(arr);
    return -1;
  }

  kind = PyArray_DESCR(arr)->kind;
  memset(p, 0, sizeof(*p));
  snprintf(p->name, sizeof(p->name), "%s", key);
  p->ncols = ncols;

  if (kind == 'f') {
    p->type = CONFIG_PROPERTY_REAL;
    typenum = NPY_DOUBLE;
  } else if (kind == 'i' || kind == 'u' || kind == 'b') {
    p->type = CONFIG_PROPERTY_INT;
    typenum = NPY_INT;
  } else if ((kind == 'S' || kind == 'U') && ncols == 1 && PyArray_NDIM(arr) == 1) {
    /* strings: convert to fixed-width bytes */
    PyObject *bytes_arr = PyObject_CallMethod((PyObject *)arr, "astype", "s", "S");
    Py_DECREF(arr);
    if (bytes_arr == NULL) return -1;
    conv = (PyArrayObject *)PyArray_FROM_OF(bytes_arr, NPY_ARRAY_C_CONTIGUOUS);
    Py_DECREF(bytes_arr);
    if (conv == NULL) return -1;
    p->type = CONFIG_PROPERTY_STR;
    /* one extra byte per cell so every string is NUL terminated */
    p->width = (int)PyArray_ITEMSIZE(conv) + 1;
    p->data = calloc((size_t)n_atom, (size_t)p->width);
    if (p->data == NULL) { Py_DECREF(conv); PyErr_NoMemory(); return -1; }
    for (int i = 0; i < n_atom; i++)
      memcpy((char *)p->data + (size_t)i*p->width, PyArray_GETPTR1(conv, i), (size_t)p->width - 1);
    Py_DECREF(conv);
    return 1;
  } else {
    Py_DECREF(arr);
    return 0;
  }

  /* numeric: C-contiguous copy as double or int, element (i,j) at [i*ncols+j] */
  conv = (PyArrayObject *)PyArray_FROM_OTF((PyObject *)arr, typenum, NPY_ARRAY_C_CONTIGUOUS | NPY_ARRAY_FORCECAST);
  Py_DECREF(arr);
  if (conv == NULL) return -1;
  nbytes = (size_t)n_atom * (size_t)ncols * (size_t)PyArray_ITEMSIZE(conv);
  p->data = malloc(nbytes > 0 ? nbytes : 1);
  if (p->data == NULL) { Py_DECREF(conv); PyErr_NoMemory(); return -1; }
  memcpy(p->data, PyArray_DATA(conv), nbytes);
  Py_DECREF(conv);
  return 1;
}

/* Fill `atoms` from a (3,3) cell with lattice vectors as rows and a    */
/* mapping of names to per-atom numpy arrays, e.g. ase.Atoms.arrays     */
/* with "positions" renamed "pos" and "numbers" renamed "Z".            */
/* All data is copied, so nothing in `atoms` refers to Python objects.  */
static int update_atoms_structure(int n_atom, PyObject *cell, PyObject *arrays, Atomeyelib_atoms *atoms)
{
  int i, j, status;
  Py_ssize_t n_items, k;
  PyObject *items = NULL, *item, *pykey, *value;
  PyArrayObject *cell_arr = NULL;
  const char *key;

  atoms->n_atom = n_atom;
  atoms->properties = NULL;
  atoms->n_property = 0;
  atoms->allocated = 0;

  cell_arr = (PyArrayObject *)PyArray_FROM_OTF(cell, NPY_DOUBLE, NPY_ARRAY_C_CONTIGUOUS | NPY_ARRAY_FORCECAST);
  if (cell_arr == NULL) goto fail;
  if (PyArray_NDIM(cell_arr) != 2 || PyArray_DIM(cell_arr, 0) != 3 || PyArray_DIM(cell_arr, 1) != 3) {
    PyErr_SetString(PyExc_ValueError, "cell must have shape (3,3)");
    goto fail;
  }
  for (i=0; i<3; i++)
    for (j=0; j<3; j++)
      atoms->lattice[i][j] = *(double *)PyArray_GETPTR2(cell_arr, i, j);
  Py_CLEAR(cell_arr);

  if (!PyMapping_Check(arrays)) {
    PyErr_SetString(PyExc_ValueError, "arrays must support mapping protocol");
    goto fail;
  }
  items = PyMapping_Items(arrays);
  if (items == NULL) goto fail;
  n_items = PyList_Size(items);

  atoms->properties = (Config_property *)calloc((size_t)(n_items > 0 ? n_items : 1), sizeof(Config_property));
  if (atoms->properties == NULL) { PyErr_NoMemory(); goto fail; }
  atoms->allocated = 1;

  for (k = 0; k < n_items; k++) {
    item = PyList_GetItem(items, k);            /* borrowed */
    pykey = PyTuple_GetItem(item, 0);           /* borrowed */
    value = PyTuple_GetItem(item, 1);           /* borrowed */
    if (!PyUnicode_Check(pykey)) {
      PyErr_SetString(PyExc_ValueError, "All keys in arrays must be strings");
      goto fail;
    }
    key = PyUnicode_AsUTF8(pykey);
    if (key == NULL) goto fail;
    status = copy_property(key, value, n_atom, &atoms->properties[atoms->n_property]);
    if (status < 0) goto fail;
    if (status > 0) atoms->n_property++;
  }
  Py_DECREF(items);
  return 1;

 fail:
  Py_XDECREF(cell_arr);
  Py_XDECREF(items);
  atomeyelib_free_atoms(atoms);
  return 0;
}

static char atomeye_open_window_doc[]=
  "iw = _atomeye.open_window(mod_id=0, copy=-1, nowindow=0) -- open a new AtomEye window";

static PyObject*
atomeye_open_window(PyObject *self, PyObject *args)
{
  int mod_id = 0, icopy = -1, iw, argc;
  char outstr[255];
  char *argv[3];
  Atomeyelib_atoms atoms;
  static int atomeye_initialised = 0;
  int nowindow = 0;

  if (!PyArg_ParseTuple(args, "|iii", &mod_id, &icopy, &nowindow))
    return NULL;

  if (!atomeye_initialised) {
    memset(&atoms, 0, sizeof(atoms));

    argv[0] = (char *)malloc(20);
    argv[1] = (char *)malloc(20);
    argv[2] = (char *)malloc(20);
    strcpy(argv[0], "A");
    strcpy(argv[1], "-nostdin");
    argc = 2;
    if (nowindow) {
      strcpy(argv[2], "-nowindow");
      argc = 3;
    }
  
    if (on_redraw(mod_id, 0, &atoms)) {
      atomeyelib_init(argc, argv, &atoms);
    } else
      atomeyelib_init(argc, argv, NULL);

    atomeyelib_set_handlers(&on_click_atom, &on_close, &on_advance, &on_new, &on_redraw);

    atomeyelib_free_atoms(&atoms);
    free(argv[0]);
    free(argv[1]);
    free(argv[2]);

    atomeye_initialised = 1;
  }

  iw = atomeyelib_open_window(mod_id, icopy);

  if (iw == -1) {
    sprintf(outstr, "Bad copy window id %d", icopy);
    PyErr_SetString(PyExc_RuntimeError, outstr);
    return NULL;
  } else if (iw == -2) {
    sprintf(outstr, "Cannot allocate sufficient stack space for AtomEye thread");
    PyErr_SetString(PyExc_RuntimeError, outstr);
    return NULL;   
  }

  return PyLong_FromLong((long)iw);
}

static char atomeye_set_handlers_doc[]=
  "_atomeye.set_handlers(on_click, on_close, on_advance)";

static PyObject*
atomeye_set_handlers(PyObject *self, PyObject *args)
{
  if (!PyArg_ParseTuple(args, "OOOOO", &on_click_atom_pyfunc, &on_close_pyfunc, 
			&on_advance_pyfunc, &on_new_pyfunc, &on_redraw_pyfunc))
    return NULL;

  if (!PyCallable_Check(on_click_atom_pyfunc)) {
    PyErr_SetString(PyExc_TypeError, "Need a callable object!");
    return NULL;
  }

  if (!PyCallable_Check(on_close_pyfunc)) {
    PyErr_SetString(PyExc_TypeError, "Need a callable object!");
    return NULL;
  }

  if (!PyCallable_Check(on_advance_pyfunc)) {
    PyErr_SetString(PyExc_TypeError, "Need a callable object!");
    return NULL;
  }

  if (!PyCallable_Check(on_new_pyfunc)) {
    PyErr_SetString(PyExc_TypeError, "Need a callable object!");
    return NULL;
  }

  if (!PyCallable_Check(on_redraw_pyfunc)) {
    PyErr_SetString(PyExc_TypeError, "Need a callable object!");
    return NULL;
  }

  Py_INCREF(on_click_atom_pyfunc);
  Py_INCREF(on_advance_pyfunc);
  Py_INCREF(on_close_pyfunc);
  Py_INCREF(on_new_pyfunc);
  Py_INCREF(on_redraw_pyfunc);
  
  Py_INCREF(Py_None);
  return Py_None;
}

static char atomeye_redraw_doc[]=
  "_atomeye.redraw(iw) -- update atoms and redraw window";

static PyObject*
atomeye_redraw(PyObject *self, PyObject *args)
{
  int iw;
  char outstr[255];

  if (!PyArg_ParseTuple(args, "i", &iw))
    return NULL;

  if (!atomeyelib_queueevent(iw, ATOMEYELIB_REDRAW, "", NULL, outstr)) {
    PyErr_SetString(PyExc_RuntimeError, outstr);
    return NULL;
  }

  Py_INCREF(Py_None);
  return Py_None;
}

static char atomeye_run_command_doc[]=
  "_atomeye.run_command(iw, instr) -- run an AtomEye command";

static PyObject*
atomeye_run_command(PyObject *self, PyObject *args)
{
  int iw;
  char *instr;
  char outstr[255];
  
  if (!PyArg_ParseTuple(args, "is", &iw, &instr))
    return NULL;

  if (!atomeyelib_queueevent(iw, ATOMEYELIB_RUN_COMMAND, instr, NULL, outstr)) {
    PyErr_SetString(PyExc_RuntimeError, outstr);
    return NULL;
  }

  Py_INCREF(Py_None);
  return Py_None;
}

static char atomeye_wait_doc[] =
  "_atomeye.wait(iw) -- wait for window `iw` to complete all queued events";

static PyObject*
atomeye_wait(PyObject *self, PyObject *args)
{
  int iw;

  if (!PyArg_ParseTuple(args, "i", &iw))
    return NULL;
  
  Py_BEGIN_ALLOW_THREADS
  atomeyelib_wait(iw);
  Py_END_ALLOW_THREADS
  Py_INCREF(Py_None);
  return Py_None;
}

static char atomeye_get_visible_doc[] =
  "_atomeye.get_visible() -- return list of all visible atoms";

static PyObject*
atomeye_get_visible(PyObject *self, PyObject *args)
{
  int n_shown, *idx;
  PyObject *list = NULL, *entry = NULL;
  int i;
  
  atomeyelib_get_visible(&n_shown, &idx); //allocates pointer *idx
  list = PyList_New(0);
  for (i = 0; i < n_shown; i++) {
    entry = PyLong_FromLong(idx[i]);
    PyList_Append(list, entry);
    Py_DECREF(entry);
  }
  free(idx); // free temporary memory
  return list;
}

static PyMethodDef atomeye_methods[] = {
  {"open_window", atomeye_open_window, METH_VARARGS, atomeye_open_window_doc},
  {"set_handlers", atomeye_set_handlers, METH_VARARGS, atomeye_set_handlers_doc},
  {"redraw", atomeye_redraw, METH_VARARGS, atomeye_redraw_doc},
  {"run_command", atomeye_run_command, METH_VARARGS, atomeye_run_command_doc},
  {"wait", atomeye_wait, METH_VARARGS, atomeye_wait_doc},
  {"get_visible", atomeye_get_visible, METH_VARARGS, atomeye_get_visible_doc},
  {NULL, NULL}
};

static struct PyModuleDef AtomEye =
{
    PyModuleDef_HEAD_INIT,
    "_atomeye", /* name of module */
    atomeye_doc, /* module documentation, may be NULL */
    1,   /* size of per-interpreter state of the module, or -1 if the module keeps state in global variables. */
    atomeye_methods
};

PyMODINIT_FUNC
PyInit__atomeye(void)
{
    import_array();
    return PyModule_Create(&AtomEye);
}
