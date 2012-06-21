SUBROUTINE DIWRFOU(KNMAX,KDGLL,KDGLG,KDGLMX,KNUMF,KIND &
 &,KMTAGDISTFO,KNUM,KIOPROC,KDIM,PFO)

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NPROC    ,NPRINTLEV,NPRGPEW  ,NPRGPNS
USE YOMMP    , ONLY : MYPROC   ,NFRSTLAT ,NLSTLAT  ,NPRCIDS
USE YOMMPI   , ONLY : MREALT
USE YOMDIM   , ONLY : NDGUNG   ,NDGUXG
USE MPL_MODULE

#ifdef DOC

!**** *DIWRFOU*  - SEND OR RECEIVE FOURIER SPACE DATA (OUTPUT)

!     Purpose.
!     --------
!       Collects DM-local Fourier space data of truncation KNMAX
!        and DM-local latitudes 1 to KDGLL. The DM-global array
!        to be written has truncation KNMAX and latitudes 1 to KDGLG.
!        All wave numbers 0 to KNMAX are communicated even if zero
!        (reduced grid is currently not taken in account for simplification).
!       Only works for LSPLIT=.FALSE., LAPPLE=.TRUE. 
!       One call of MPL_SEND and MPL_RECV communicates the KNUMF fields.

!**   Interface.
!     ----------
!        *CALL* *DIWRFOU(.....)*

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KNMAX        - truncation. 
!          KDGLL        - DM-local number of latitudes which are treated
!                         in slow Fourier transforms by the current proc.
!          KDGLG        - DM-global number of latitudes.
!          KDGLMX       - is above or equal to the max of KDGLL on all procs. 
!          KNUMF        - number of fields.
!          KIND         - 0: send data; 1: receive data.
!          KMTAGDISTFO  - 'tag' number.
!          KNUM         - index of field.
!          KIOPROC      - processor which gathers data.
!          KDIM         - dimension of PFO: is > or = KDGLG*(2*KNMAX+1)*KNUMF

!        INPUT/OUTPUT:
!          PFO          - field to be communicated.
!                         as input: the DM-local field of the current proc.
!                         as output: the DM-global field.

!        Implicit arguments :
!        --------------------

!     Externals.
!     ----------
!       Calls MPL_SEND, MPL_RECV, SET2PE. 

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD (CNRM/GMAP), written after DIWRGRID. 

!     Modifications.
!     --------------
!        Original : FEB 1999
!        Modified by G> Radnoti 99/11/07  ALADIN geometry
!        Modified: 00-09-01 by D.Dent : MPE to MPL conversion

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * DUMMY:
INTEGER_M,INTENT(IN) :: KNMAX
INTEGER_M,INTENT(IN) :: KDGLL
INTEGER_M,INTENT(IN) :: KDGLG
INTEGER_M,INTENT(IN) :: KDGLMX
INTEGER_M,INTENT(IN) :: KNUMF
INTEGER_M,INTENT(IN) :: KIND
INTEGER_M,INTENT(IN) :: KMTAGDISTFO
INTEGER_M,INTENT(IN) :: KNUM
INTEGER_M,INTENT(IN) :: KIOPROC
INTEGER_M,INTENT(IN) :: KDIM
REAL_B,INTENT(INOUT) :: PFO(KDIM)

! * LOCAL INTEGER:
INTEGER_M :: IERR
INTEGER_M :: IFOTOT
INTEGER_M :: IFOTOTG
INTEGER_M :: IFOTOTMX
INTEGER_M :: IGL1
INTEGER_M :: IGL2
INTEGER_M :: ILEN
INTEGER_M :: ILENB
INTEGER_M :: IOFF
INTEGER_M :: IRCV
INTEGER_M :: ISENDER
INTEGER_M :: ITAG
INTEGER_M :: ITAGR
INTEGER_M :: JA
INTEGER_M :: JB
INTEGER_M :: JF

! * LOCAL REAL:
REAL_B :: ZFLD(KDGLMX*(2*KNMAX+1)*KNUMF)
REAL_B :: ZFOTOT(KDGLG*(2*KNMAX+1)*KNUMF)

! ------------------------------------------------------------------

!*  0. PRELIMINARY INITIALISATIONS.
!   -------------------------------

IFOTOT=KDGLL*(2*KNMAX+1)
IFOTOTG=KDGLG*(2*KNMAX+1)
IFOTOTMX=KDGLMX*(2*KNMAX+1)

! ------------------------------------------------------------------

!*  1. SENDS DM-LOCAL FIELDS TO THE OUTPUT NODE 'KIOPROC'.
!   ------------------------------------------------------

IF (KIND == 0) THEN

  IF (IFOTOT > 0) THEN
    ILEN=IFOTOT*KNUMF
    ITAG=KMTAGDISTFO
    IF(KIOPROC /= MYPROC)THEN
      CALL MPL_SEND(PFO(1:ILEN),KDEST=NPRCIDS(KIOPROC),KTAG=ITAG, &
             &   CDSTRING='DIWRFOU:')
      IF (NPRINTLEV == 2) THEN
        WRITE(NULOUT,*) 'DIWRFOU : send Fourier space field', &
         &' num ',KNUM,' from ',MYPROC,' to ',KIOPROC,&
         &' with tag ',ITAG
      ENDIF
    ENDIF
  ENDIF

ENDIF

! ------------------------------------------------------------------

!*  2. RECEIVES DM-LOCAL FIELDS FROM OTHER PROCESSORS.
!   --------------------------------------------------

IF (KIND == 1) THEN

  DO JB=1,NPRGPEW
    DO JA=1,NPRGPNS

      CALL SET2PE(IRCV,JA,JB,0,0)
      ILENB=IFOTOTMX*KNUMF
      ITAG=KMTAGDISTFO
      IF (IRCV /= KIOPROC) THEN
        CALL MPL_RECV(ZFLD(1:ILENB),KSOURCE=NPRCIDS(IRCV),KTAG=ITAG, &
         & KFROM=ISENDER,KRECVTAG=ITAGR,CDSTRING='DIWRFOU:')
        IF (NPRINTLEV == 2) THEN
          WRITE(NULOUT,*) 'DIWRFOU : recv Fourier space field', &
           &' num ',KNUM,' from ',ISENDER,' to ',KIOPROC, &
           &' with tag ',ITAGR
        ENDIF
      ELSE
        ZFLD(1:IFOTOT*KNUMF)=PFO(1:IFOTOT*KNUMF)
      ENDIF

      IGL1=MAX(NFRSTLAT(JA),NDGUNG)
      IGL2=MIN(NLSTLAT(JA),NDGUXG)
      IF (JA > 1) THEN
        IOFF=(NLSTLAT(JA-1)+1-NFRSTLAT(1))*(1+2*KNMAX)*KNUMF
      ELSE
        IOFF=0
      ENDIF
      ILEN=(IGL2+1-IGL1)*(1+2*KNMAX)*KNUMF
      ZFOTOT(IOFF+1:IOFF+ILEN)=ZFLD(1:ILEN)

    ENDDO
  ENDDO

  PFO(1:IFOTOTG*KNUMF)=ZFOTOT(1:IFOTOTG*KNUMF)

ENDIF

! ------------------------------------------------------------------

RETURN
END SUBROUTINE DIWRFOU
