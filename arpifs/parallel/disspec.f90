SUBROUTINE DISSPEC(KASPIO,KNUM,KIND,KLEV,KSPEC2,PSPEC,LDREADBL)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETV   ,NPTRLL   ,&
            &NBSETLEV ,NBSETSP
USE YOMMPG   , ONLY : NPOSSP
USE YOMDIM   , ONLY : NFLEVG   ,NSPEC2   ,NS3D     ,NS2D
USE YOMCT0   , ONLY : NPROC    ,NPRTRW   ,NPRINTLEV
USE YOMTAG   , ONLY : MTAGDISTSP
USE YOMMPI   , ONLY : MREALT

#ifdef DOC

!**** *DISSPEC*  - SEND OR RECEIVE SPECTRAL DATA          

!     Purpose.
!     --------
!           ARPEGE file.

!**   Interface.
!     ----------
!        *CALL* *DISSPEC(.....)*

!        Explicit arguments :
!        --------------------
!           - KASPIO(INPUT) : IO processor involved
!           - KNUM (INPUT) : ARPEGE file number
!           - KIND (INPUT) : 0 -> SEND
!                            1 -> RECV
!           - KLEV (INPUT) : level
!           - PSPEC [INPUT (krcv=0) / OUTPUT (krcv=1)] : spectral field

!        Implicit arguments :
!        --------------------

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------
!        95-xx-xx : Original
!        Modified : 97-12-08 R. El Khatib NPRINTLEV
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KASPIO
INTEGER_M :: KIND
INTEGER_M :: KLEV
INTEGER_M :: KNUM
INTEGER_M :: KSPEC2

!     DUMMY LOGICAL SCALARS
LOGICAL LDREADBL




REAL_B :: PSPEC(KSPEC2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBSET, IERR, ILEN, ILEVEL, ILOCLV, IPARAM,&
             &ISENDER, ISND, ITAG, ITAGR, JA


IF (KLEV == 0) THEN
  IBSET=NBSETSP
ELSE
  IBSET=NBSETLEV(KLEV)
  ILOCLV=KLEV-NPTRLL(NBSETLEV(KLEV))+1
ENDIF
IF (LDREADBL) THEN
  IPARAM=KNUM+NS3D*NFLEVG+NS2D
ELSE
  IPARAM=KNUM
ENDIF
ILEVEL=KLEV

IF (KIND == 0) THEN

!     distribute field to nodes

  DO JA=1,NPRTRW
    ILEN = NPOSSP(JA+1)-NPOSSP(JA)
    IF ( ILEN > 0 ) THEN
      CALL SET2PE(ISND,0,0,JA,IBSET)
      ITAG=MTAGDISTSP+(IPARAM*NFLEVG+ILEVEL)*NPROC+ISND
      IF((NPROC > 1).AND.(NPRCIDS(ISND) /= MYPROC))THEN
        CALL MPE_SEND(PSPEC(NPOSSP(JA)),ILEN,MREALT,&
         &NPRCIDS(ISND),ITAG,0,0,0,IERR)
        IF (IERR < 0) CALL ABOR1('DISSPEC : ERROR IN MPE_SEND')
        IF (NPRINTLEV == 2) THEN
          WRITE(NULOUT,*) 'DISSPEC : send spectral field',&
           &' to ',NPRCIDS(ISND),' with tag ',ITAG
        ENDIF
      ENDIF
    ENDIF
  ENDDO

ELSE

!     Receive field

  IF (IBSET == MYSETV) THEN
    IF (NSPEC2 > 0) THEN
      ISND=KASPIO
      ITAG=MTAGDISTSP+(IPARAM*NFLEVG+ILEVEL)*NPROC+MYPROC
      IF((NPROC > 1).AND.(NPRCIDS(ISND) /= MYPROC)) THEN
        CALL MPE_RECV(PSPEC,NSPEC2,MREALT,NPRCIDS(ISND),ITAG,0,0,&
         &0,ILEN,ISENDER,ITAGR,IERR)
        IF (IERR < 0) CALL ABOR1('DISSPEC : ERROR IN MPE_RECV')
        IF (NPRINTLEV == 2) THEN
          WRITE(NULOUT,*) 'DISSPEC : recv spectral field',&
           &' from ',ISENDER,' with tag ',ITAGR
        ENDIF
        IF (ILEN /= NSPEC2) THEN
          CALL ABOR1('DISSPEC: INVALID RECEIVE MESSAGE LENGHT')
        ENDIF
      ENDIF
    ENDIF
  ENDIF

ENDIF

RETURN
END SUBROUTINE DISSPEC
