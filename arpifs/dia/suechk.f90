      SUBROUTINE SUECHK


      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NFLEV    ,NFTHER   ,
     &            NFPASS
      USE YOMCHK   , ONLY : JPGPCHK  ,JPFLDCHK ,LECHKEVO ,LECHKTND ,
     &            LECHKPS  ,NXCHK    ,NYCHK    ,NNFCHK   ,NFRQCHK  ,
     &            NFLDCHK  ,NGPCHK   ,NLENCHK  ,NCHKTEND

#ifdef DOC

!     PURPOSE
!     -------
!       INITIALIZE CONSTANTS FOR EVOLUTION DIAGNOSTICS

!     INTERFACE
!     ---------
!       *CALL* *SUECHK*

!     EXPLICIT ARGUMENTS : None
!     ------------------

!     IMPLICIT ARGUMENTS : COMMON YEMCHK
!     ------------------

!     REFERENCE
!     ---------
!        ARPEGE/ALADIN documentation

!     AUTHOR
!     ------
!        Gabor Radnoti GMAP/MICECO

!     MODIFICATIONS
!     -------------

!        Original: 1992.12.24
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        Modified by D. Giard     : 94-09-15 YEMCTEND moved to YEMCHK
!        Modified by D. Giard     : 95-02-20 tend. diagn. optional (LECHKTND)
!                                            freq. of diagnostics (NFRQCHK)
!        Modified by D. Giard     : 95-12-04 Ps instead of ln(PS) if LECHKPS 
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
#include "namchk.h"

!       1. SET UP DEFAULT VALUES FOR NAMCHK
!          --------------------------------

!        1.1 Set implicit default values

      LECHKEVO= .FALSE.
      LECHKTND= .FALSE.
      LECHKPS = .FALSE.
      NFRQCHK= 1
      NFLDCHK= 1
      NGPCHK= 0
! DEFAULT-FIELD: SURFACE PRESSURE
      NNFCHK(1)= NFLEV*(NFPASS+NFTHER+4)+1
      DO JF=2,JPFLDCHK
        NNFCHK(JF)= -999
      ENDDO
      DO J=1,JPGPCHK
        NXCHK(J)= -999
        NYCHK(J)= -999
      ENDDO

!        1.2 Modify default values according to LECMWF

      IF (LECMWF) THEN
      ELSE
      ENDIF


!       2. READ AND CHECK NAMCHK
!          ---------------------

!        2.1 Read the namelist

      CALL POSNAM(NULNAM,'NAMCHK')
      READ(NULNAM,NAMCHK)

!        2.2 Check values

      IF (LECHKEVO) THEN
        NFLDCHK= MIN(JPFLDCHK,MAX(1,NFLDCHK))
        NFRQCHK= MAX(1,ABS(NFRQCHK))
        DO JF=1,NFLDCHK
          NNFCHK(JF)= MIN(NFLEV*(NFPASS+NFTHER+4)+1,MAX(1,NNFCHK(JF)))
        ENDDO
        NGPCHK= MIN(JPGPCHK,MAX(0,NGPCHK))
        IF (NGPCHK.GT.0) THEN
          DO J=1,NGPCHK
            NXCHK(J)= MIN(NDLON,MAX(1,NXCHK(J)))
            NYCHK(J)= MIN( NDGL,MAX(1,NYCHK(J)))
          ENDDO
        ELSEIF (.NOT.LECHKTND) THEN
          WRITE(NULOUT,*) ' !! NO EVOLUTION DIAGNOSTICS REQUIRED !!'
          LECHKEVO=.FALSE.
        ENDIF
      ENDIF

!        2.3 Compute additional values

      IF (LECHKTND) THEN
        NCHKTEND= NFLDCHK*NDLON*NDGL
      ELSE
        NCHKTEND= 1
      ENDIF
      NLENCHK = NFLDCHK*(NGPCHK+2)

!        2.4 Print

      IF (LECHKEVO) THEN
        WRITE(NULOUT,*) '  '
        WRITE(NULOUT,*) ' **** EVOLUTION DIAGNOSTICS REQUIRED ****'
        WRITE(NULOUT,*) ' **** COMMON /YEMCHK/ ****'
        WRITE(NULOUT,*) ' NUMBER OF FIELDS IN DIAGNOSTICS : ',NFLDCHK
        WRITE(NULOUT,*) '  REQUIRED FIELDS : ',(NNFCHK(JF),JF=1,NFLDCHK)
        IF (LECHKPS)
     &    WRITE(NULOUT,*) '  CONVERSION ln(Ps) -> Ps WHENEVER REQUIRED' 
        IF (LECHKTND)
     &    WRITE(NULOUT,*) ' GLOBAL DIAGNOSTICS FOR TENDENCIES REQUIRED'
        WRITE(NULOUT,*) ' FREQUENCY OF DIAGNOSTICS : ',NFRQCHK,' s'
        IF (NGPCHK.GT.0) THEN
          WRITE(NULOUT,*) ' LOCAL DIAGNOSTICS REQUIRED'
          WRITE(NULOUT,*) ' NUMBER OF GRIDPOINTS : ',NGPCHK
          WRITE(NULOUT,*) '   LATITUDE  INDEX : ',(NYCHK(J),J=1,NGPCHK)
          WRITE(NULOUT,*) '   LONGITUDE INDEX : ',(NXCHK(J),J=1,NGPCHK)
        ENDIF
        WRITE(NULOUT,*) '  '
      ENDIF

      RETURN
      END SUBROUTINE SUECHK
