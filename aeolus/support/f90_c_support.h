/* header file defining global definitions
   for the support functions for the Aeolus L2BP software */

/* #[ Description:
   ---------------------------------------------
   Modifications:
   10-Apr-2014 J. de Kloe  initial version
*/

/* keep the dirhandle global to share it between the 
   opendir, closedir and get_next_direntry functions */
DIR *dirhandle;


/* vars to interface to glob commands */
glob_t globhandle;
int lastreportedglobresult;

/* vars to interface to regexp commands */
regex_t regex;

