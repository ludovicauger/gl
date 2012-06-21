#include "fortint.h"

void csgnbt_(
  fortint * kout,
  fortint * kin,
  fortint * kpos,
  fortint * kret) {

fortint value = *kin;
unsigned fortint sign = (value < 0 ) ? (1 << ((*kpos)-1)) : 0;
unsigned fortint mask = ~(-1 << ((*kpos)-1));

  if( value < 0 )
    *kout = ((-value) & mask) | sign;
  else
    *kout = (value & mask);

  *kret = 0;
  return;
}

void csgnbt(
  fortint * kout,
  fortint * kin,
  fortint * kpos,
  fortint * kret) {

  csgnbt_(kout,kin,kpos,kret);
}
