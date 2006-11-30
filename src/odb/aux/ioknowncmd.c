#include "iostuff.h"

typedef struct known_cmd_t {
  char *label;
  char *packcmd;
  char *pack_to;
  char *unpackcmd;
  char *unpack_from;
  char *suffix;
  Boolean has_incore; /* true if in-memory rather than unix-command is available */
} Known_CMD;

char *
IOknowncmd(const char *label, Boolean read_only, Boolean *has_incore, char **suffix)
{
  static const Known_CMD kcmd[] = {
    { "#gzip",
      "gzip -c "  , " > %s", 
      "gunzip -c ", " < %s" , 
      ".gz", true }, /* testing with zlib soon (.. hmm, when did I promise this? 5 years ago to please some people ;-?) */
    { "#bzip2",
      "bzip2 -c "  , " > %s", 
      "bunzip2 -c ", " < %s", 
      ".bz2", false },
    { "#compress",
      "compress -c -f "  , " > %s", 
      "uncompress -c ", " < %s", 
      ".Z", false },
    { "#pack",
      "pack -f "  , " %s", 
      "unpack ", " %s" , 
      ".z", false },
    { "#pkzip",
      "gzip -c "  , " %s", 
      "gunzip -c ", " %s" , 
      ".zip", false },
    { "#pcma",
      "pcma  -w 1m ", " -o %s", 
      "upcma -r 1m ", " -i %s", 
      NULL, false },
    { "#tfecfs",
      "to_ecfs "  , " %s", 
      "from_ecfs ", " %s", 
      NULL, false },
    { "#user",
      "$ODB_USER_PACK "  , " %s", 
      "$ODB_USER_UNPACK ", " %s", 
      NULL, false },
    NULL
  };

  char *cmd = NULL;

  if (has_incore) *has_incore = false;
  if (suffix) *suffix = NULL;

  if (label && *label == '#') {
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
      const Known_CMD *pcmd = &kcmd[j];
      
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

	if (has_incore) *has_incore = pcmd->has_incore;
	if (suffix && pcmd->suffix) *suffix = STRDUP(pcmd->suffix);

	break; /* for (;;) */
      }

      j++;
    } /* for (;;) */
    
    FREE(plabel);
    if (flags) FREE(flags);
  } /* if (label && *label == '#') */

  if (!cmd) cmd = STRDUP(label); /* STRDUP will return blank string if label points to nothing */

  return cmd;
}
