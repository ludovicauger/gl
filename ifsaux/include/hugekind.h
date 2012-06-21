!*    kindef: define default KIND macros
! --------------------------------------


USE PARKIND2, ONLY : JPIH, JPRH


#ifndef INTEGER_H
#define INTEGER_H INTEGER(KIND=JPIH)
#endif

#ifndef REAL_H
#define REAL_H REAL(KIND=JPRH)
#endif

#ifndef _0H
#define _0H  0.0_JPRH
#define _05H 0.5_JPRH
#define _1H  1.0_JPRH
#define _2H  2.0_JPRH
#endif

! --------------------------------------
