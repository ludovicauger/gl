SUBROUTINE EBIPAUX(PGTF,PFBUF,KFIELDS,KLENGTF,KLENBUF,KENDROWL,&
                 & KENDM,LDBIX,KSTAGTF,KPROCL,KSTAGT0B,KPNTGTB1)

!**** *EBIPAUX* - Control routine for biperiodization of auxiliary fields
!                 (used for d3 variable in NHS)
!
!     Purpose.    
!     --------
!        Calls ESPLIN for cubic spline biperiodization of auxiliary 
!        fields (in x direction in grid point space before direct 
!        transformations when we have access to the whole row for 
!        a given latitude, and in y direction in Fourier space after 
!        transposition when we have access to all latitudes for a 
!        given zonal wave number m).
!
!**   Interface.
!     ----------
!        *CALL* *EBIPAUX(...)
!        Explicit arguments :
!        --------------------
!        PGTF - buffer in GP (containing whole rows for latitudes)
!        PFBUF - buffer in FS (containg whole columns for wave numbers)
!        KFIELDS - number of fields to be processed (NFLEVG*number 
!               of auxiliary variables in x direction (in GP) and 
!               2*NFLEVL*number of auxiliary variables in y direction 
!               (in FS))
!        KENDROWL - number of rows to be processed
!        KENDM - number of wave numbers to be processed
!        LDBIX - .T. for periodization in x direction
!
!     Method.
!     -------
!        This routine is passed as an external to the transform package
!        when calling EDIR_TRANS. Inside the transform package the 
!        routine is invoked from routines EFTDIR_CTL and ELTDIR_CTL. 
!
!     Author.
!     -------
!        P. Smolikova
!
!     Modifications.
!     --------------
!        Original : 02-03-31
!
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDLON, NDLUNG, NDLUXG, NDLUXL, NDGLG, &
      & NDGUNG, NDGUXG
USE YOMMP    , ONLY : MYSETB, NPTRFLOFF
USE YOMGEM   , ONLY : NLOEN
USE YOMCT0   , ONLY : NPROC

IMPLICIT NONE

! Dummy arguments
INTEGER_M :: KFIELDS
INTEGER_M :: KLENGTF
INTEGER_M :: KLENBUF
INTEGER_M :: KENDROWL
INTEGER_M :: KENDM
INTEGER_M :: KSTAGTF(KENDROWL)
INTEGER_M :: KPROCL(NDGLG)
INTEGER_M :: KSTAGT0B(NPROC)
INTEGER_M :: KPNTGTB1(KENDM,NDGLG)
REAL_B    :: PGTF(KFIELDS,KLENGTF)
REAL_B    :: PFBUF(KLENBUF)
LOGICAL   :: LDBIX

! Local variables
REAL_B    :: ZWORKG(NDLON,KFIELDS)
REAL_B    :: ZWORKM(KFIELDS,NDGLG)
INTEGER_M :: ISTA, ISTART, IDLSM, ILEN1, ILEN2, IDGSA, IDGEN, &
	   & IPROC, JGL, JJ, JI, JMLOC

IF (LDBIX) THEN

  DO JGL=1,KENDROWL ! cycle over latitudes

    ZWORKG(:,:)=_ZERO_
    ISTA=KSTAGTF(JGL)
    ILEN1=NDLUXL(NPTRFLOFF+JGL,MYSETB)
    ILEN2=NLOEN(JGL)

    IDGSA=1
    IDGEN=1
    ISTART=1
    IDLSM=NDLON

    DO JJ=1,KFIELDS
      DO JI=1,ILEN1
        ZWORKG(JI,JJ)=PGTF(JJ,ISTA+JI)
      ENDDO

      CALL ESPLIN(NDLUNG,NDLON,1,1,NDLUXG,1,ISTART,IDLSM,IDGSA, &
      & IDGEN,1,ZWORKG(:,JJ),0,.TRUE.,.FALSE.)

      DO JI=1,ILEN2
        PGTF(JJ,ISTA+JI)=ZWORKG(JI,JJ)
      ENDDO
    ENDDO

  ENDDO ! cycle over latitudes

ELSE

  DO JMLOC=1,KENDM ! cycle over local wave number on this PE

    IDGSA=1
    IDGEN=NDGLG
    ISTART=1
    IDLSM=1

    DO JJ=1,KFIELDS

      DO JGL=1,NDGLG ! cycle over latitudes
        IPROC=KPROCL(JGL)
        ISTA=(KSTAGT0B(IPROC) + KPNTGTB1(JMLOC,JGL))*KFIELDS
        ZWORKM(JJ,JGL)=PFBUF(ISTA+JJ)
      ENDDO ! cycle over latitudes

      CALL ESPLIN(1,1,NDGUNG,NDGLG,1,NDGUXG,ISTART,IDLSM,IDGSA, &
      & IDGEN,1,ZWORKM(JJ,:),0,.FALSE.,.TRUE.)

      DO JGL=1,NDGLG ! cycle over latitudes
        IPROC=KPROCL(JGL)
        ISTA=(KSTAGT0B(IPROC) + KPNTGTB1(JMLOC,JGL))*KFIELDS
        PFBUF(ISTA+JJ)=ZWORKM(JJ,JGL)
      ENDDO ! cycle over latitudes

    ENDDO

  ENDDO ! cycle over local wave number on this PE

ENDIF

RETURN
END SUBROUTINE EBIPAUX

