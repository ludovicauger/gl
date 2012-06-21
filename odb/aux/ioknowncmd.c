#include "iostuff.h"

typedef struct known_cmd_t {
  char *label;
  char *packcmd;
  char *pack_to;
  char *unpackcmd;
  char *unpack_from;
} Known_CMD;

char *
IOknowncmd(const char *label, Boolean read_only)
{
  static Known_CMD kcmd[] = 
    {
      { "#gzip",
	  "gzip -c "  , " > %s", 
	  "gunzip -c ", " < %s" },
      { "#pcma",
	  "pcma  -w 1m ", " -o %s", 
	  "upcma -r 1m ", " -i %s" },
      { "#tfecfs",
	  "to_ecfs "  , " %s", 
	  "from_ecfs ", " %s" },
      { "#user",
	  "$ODB_USER_PACK "  , " %s", 
	  "$ODB_USER_UNPACK ", " %s" },
      NULL
    };

  char *cmd = NULL;

  if (*label == '#') {
    int j = 0;
    char *plabel = STRDUP(label);
    char *p = strchr(plabel,' ');
    char *flags = NULL;

    if (p) {
      int flags_offset = (p - plabel);
      flags = STRDUP(plabel+flags_offset);
      *p = '\0';
    }
    
    for (;;) {
      Known_CMD *pcmd = &kcmd[j];
      
      if (!pcmd->label) break;
      
      if (strcmp(plabel, pcmd->label) == 0) {
	int cmdlen = 0;

	if (read_only) {
	  if (pcmd->unpackcmd[0] == '$') {
	    char *env = getenv(&pcmd->unpackcmd[1]);
	    if (!env) {
	      fprintf(stderr,
		      "Unable to unpack '%s': Variable '%s' is not defined\n",
		      label, pcmd->unpackcmd);
	      break; /* for (;;) */
	    }
	  }
	  cmdlen = strlen(pcmd->unpackcmd) + strlen(pcmd->unpack_from);
	}
	else {
	  if (pcmd->packcmd[0] == '$') {
	    char *env = getenv(&pcmd->packcmd[1]);
	    if (!env) {
	      fprintf(stderr,
		      "Unable to pack '%s': Variable '%s' is not defined\n",
		      label, pcmd->packcmd);
	      break; /* for (;;) */
	    }
	  }
	  cmdlen = strlen(pcmd->packcmd) + strlen(pcmd->pack_to);
	}

	if (flags) cmdlen += strlen(flags);
	cmdlen++;

	ALLOC(cmd,cmdlen);

	strcpy(cmd,read_only?pcmd->unpackcmd:pcmd->packcmd);
	if (flags) strcat(cmd,flags);
	strcat(cmd,read_only?pcmd->unpack_from:pcmd->pack_to);

	break; /* for (;;) */
      }

      j++;
    } /* for (;;) */
    
    FREE(plabel);
    if (flags) FREE(flags);
  }

  if (!cmd) cmd = STRDUP(label);

  return cmd;
}
