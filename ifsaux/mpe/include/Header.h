#include <sys/types.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <stdio.h>

/********************** Programming style definitions **********************/
 
#define BEGIN       {
#define END         }
#define PRIVATE     static
#define PUBLIC      extern
#define SECURE      volatile
#define DEFINE
#define IS          ==
#define IS_NOT      !=
#define NIL         0  /* Default value for non allocated memory pointer   */
#define NULL        0  /* Default value for zero value integer             */
#define ENABLE      1  /* Authorized access to the package                 */
#define DISABLE     0  /* Package access denied                            */
#define TRUE        1
#define FALSE       0
