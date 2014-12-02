#include <Python.h>
raiseexception_(char *message, int longueur) {
  char *message2;
  message2=strndup(message, longueur);
  PyErr_SetString(PyExc_RuntimeError, message2);
}
raisewarning_(char *message, int longueur) {
  char *message2;
  message2=strndup(message, longueur);
  PyErr_WarnEx(PyExc_RuntimeWarning, message2, 1);
}
