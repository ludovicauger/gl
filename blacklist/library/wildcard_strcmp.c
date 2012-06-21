
/* wildcard_strcmp.c : Shared memory thread-safe */

#ifndef WILDCARD
#define WILDCARD '.'
#endif

int wildcard_strcmp(const char *left_str, const char *right_str)
{ 
  const char *pleft_str = left_str;
  const char *pright_str = right_str;
  unsigned char irc = 
    (strlen(pleft_str) == strlen(pright_str)); /* Strings have to have equal len */
  for ( ; irc && *pleft_str && *pright_str; pleft_str++, pright_str++) {
    if (*pright_str == WILDCARD) continue; /* A wildcard --> no need to compare */
    irc = (*pleft_str == *pright_str);
  }
  return irc == 0;
}
