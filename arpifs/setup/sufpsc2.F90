SUBROUTINE SUFPSC2

!**** *SUFPSC2*  - FULL-POS HORIZONTAL SCANNING

!     PURPOSE.
!     --------
!        TO SET UP MODULE YOMFPSC2 WHICH CONTAINS THE CONTROL PARAMETERS AND
!        ARRAYS TO SCAN THE POST-PROCESSING BUFFERS PER ROW

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPSC2*

!        EXPLICIT ARGUMENTS
!        ------------------
!        NONE.

!        IMPLICIT ARGUMENTS
!        --------------------
!        See modules above.

!     METHOD.
!     -------
!        SEE DOCUMENTATION ABOUT FULL-POS

!     EXTERNALS.
!     ----------
!        BROADCINT, POSNAM.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!      G. Radnoti   : 95-01-23   full pos of aladin
!      R. El Khatib : 95-11-08   initialisation of NFPROMA
!      Modified by K. YESSAD (MARCH 1997): 
!          - parallelisation of FULL-POS.
!      Modified by N. WEDI (SUMMER 1997): corrections of bugs in the DM code.
!      Modified by V. SARAVANE (OCT 1997): some optimisations.
!      Modified : ??-??-?? J.Latour ?? tidied up by M.Hamrud
!      R. El Khatib : 98-07-29 Unification SM/DM ; communicate row length
!      R. El Khatib : 98-10-06 LFPOSBUF ; SUFPSORT ; reunification of scanning
!      R. El Khatib : 03-01-29 Remove SM aspects/cleanings
!      R. El Khatib : 03-04-17 Fullpos improvments
!      M.Hamrud     : 01-Oct-2003 CY28 Cleaning
!      R. El Khatib : 23-may-2005 NFPBLOFF
!      M. Jidane    : 19-04-2006  Correction of a bug in allocation of NFPBLOFF
!-----------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMCT0   , ONLY : NPROC
USE YOMDIM   , ONLY : NPROMA
USE YOMFPG   , ONLY : NFPRGPL  ,NFPRGPG  ,LFPOSBUF
USE YOMFPSC2 , ONLY : NFPBLOCS ,NFPROMA  ,NFPSTART ,NFPEND   ,NFPSORT  ,NFPBLOFF
USE YOMMP    , ONLY : MYPROC
USE YOMTAG   , ONLY : MTAGPART
USE YOMFPC   , ONLY : LTRACEFP

IMPLICIT NONE

#include "namfpsc2.h"

! Rows lengths for each processor
INTEGER(KIND=JPIM) :: ILENROWS(NPROC)
! Number of active/idle proc. for pp. work
INTEGER(KIND=JPIM) :: IACTIVG(1), IIDLEG(1)
! Proc. of the smallest/biggest pp. row
INTEGER(KIND=JPIM) :: IPROCN(1), IPROCX(1)

! Size of the smallest/biggest pp. row 
INTEGER(KIND=JPIM) :: ISMALLG, IBIGG
! Mean size of active pp. rows
INTEGER(KIND=JPIM) :: IMEAN

INTEGER(KIND=JPIM) :: IDIM, IBLOC, IPROMA, IRANK, ITAG, J, JROC, IPROC

REAL(KIND=JPRB) :: ZFILL(NPROC) ! Buffer fill-up ratio
REAL(KIND=JPRB) :: ZWORK(NPROC) ! Working ratio
REAL(KIND=JPRB) :: ZNUME(NPROC) ! For more statistics : numerator
REAL(KIND=JPRB) :: ZDENO(NPROC) ! For more statistics : denominator

REAL(KIND=JPRB) :: ZRFPRGPG     ! 1/NFPRGPG

CHARACTER(LEN=39) :: CLFMT='(1X,''ARRAY '',A10,'' ALLOCATED '',8I8)'
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "posnam.intfb.h"

!     ------------------------------------------------------------------

!*       1. COMPUTES SEGMENTATION 
!           ---------------------

IF (LHOOK) CALL DR_HOOK('SUFPSC2',0,ZHOOK_HANDLE)
SELECT CASE (LFPOSBUF)

CASE (.TRUE.)

!        1.1 Statistics on the lengths of non-empty output rows

!   Preinitialisation :
  ILENROWS(:)=-999

!   Fill my own row length :
  ILENROWS(MYPROC)=NFPRGPL

!   Broadcast my row length / gather the other rows lengths :
  SELECT CASE (NPROC)
  CASE (2:)
    IDIM=1
    DO JROC=1,NPROC
      ITAG=MTAGPART+NPROC+JROC
      IPROC=JROC
      CALL BROADCINT(ILENROWS(IPROC),IDIM,IPROC,ITAG)
    ENDDO
  CASE(1)
    CONTINUE
  CASE DEFAULT
    CALL ABOR1('SUFPSC2:ILLEGAL VALUE NPROC')
  END SELECT   

!   Number of active/idle processors :
  IIDLEG(1)=COUNT(ILENROWS==0)
  IACTIVG(1)=COUNT(ILENROWS>0)
  IF (IIDLEG(1)+IACTIVG(1) /= NPROC) THEN
    CALL ABOR1('SUFPSC2:ILLEGAL VALUE ILENROWS')
  ENDIF

!   Smallest and biggest rows :
  IPROCN=MINLOC(ILENROWS)
  IPROCX=MAXLOC(ILENROWS)
  ISMALLG=ILENROWS(IPROCN(1))
  IBIGG=ILENROWS(IPROCX(1))

!   Mean value of active row lengths :
  IMEAN=NINT(REAL(NFPRGPG,JPRB)/REAL(IACTIVG(1),JPRB))

  IF (LTRACEFP) THEN
    WRITE(UNIT=NULOUT,FMT='(A)') &
     & ' SUFPSC2 : GLOBAL STATISTICS FOR ALL POST-PROCESSED POINTS :'  
    WRITE(UNIT=NULOUT,FMT='('' MINIMUM SIZE OF ROWS = '',I6, &
     & '' PROC # '',I4)') ISMALLG,IPROCN  
    WRITE(UNIT=NULOUT,FMT='('' MAXIMUM SIZE OF ROWS = '',I6, &
     & '' PROC # '',I4)') IBIGG,IPROCX  
    WRITE(UNIT=NULOUT,FMT='('' MEAN SIZE OF ROWS '',I6)') IMEAN
    WRITE(UNIT=NULOUT,FMT='('' NUMBER OF IDLE PROCESSORS = '',I3)') IIDLEG(1)
  ENDIF

!        1.2 Read namelist & control

  NFPROMA=IMEAN
  CALL POSNAM(NULNAM,'NAMFPSC2')
  READ(NULNAM,NAMFPSC2)

  IPROMA=MIN(NFPROMA,NFPRGPL)
  NFPROMA=MAX(1,IPROMA+1-MOD(IPROMA,2))

CASE DEFAULT

!   Use model-shaped buffer segmentation :
  NFPROMA=NPROMA

END SELECT

!     ------------------------------------------------------------------

!*       2. COMPUTES NUMBER OF BLOCS AND RELATED CONTROL ARRAYS
!           ---------------------------------------------------

SELECT CASE (NFPRGPL)
CASE (1:)
  NFPBLOCS=(NFPRGPL-1)/NFPROMA +1
CASE (0)
  NFPBLOCS=0
CASE DEFAULT
  CALL ABOR1('SUFPSC2:ILLEGAL VALUE NFPRGPL')
END SELECT

IF (ALLOCATED(NFPSTART)) DEALLOCATE(NFPSTART)
ALLOCATE(NFPSTART(NFPBLOCS))
IF (ALLOCATED(NFPEND)) DEALLOCATE(NFPEND)
ALLOCATE(NFPEND(NFPBLOCS))
IF (ALLOCATED(NFPBLOFF)) DEALLOCATE(NFPBLOFF)
ALLOCATE(NFPBLOFF(NFPBLOCS))
IF (LTRACEFP) THEN
  WRITE(NULOUT,CLFMT) 'NFPSTART ',SIZE(NFPSTART),SHAPE(NFPSTART)
  WRITE(NULOUT,CLFMT) 'NFPEND   ',SIZE(NFPEND),SHAPE(NFPEND)
  WRITE(NULOUT,CLFMT) 'NFPBLOFF ',SIZE(NFPBLOFF),SHAPE(NFPBLOFF)
ENDIF
DO J=1,NFPBLOCS-1
  NFPSTART(J)=1
  NFPEND  (J)=NFPROMA
  NFPBLOFF(J)=NFPROMA*(J-1)
ENDDO
IF (NFPBLOCS > 0) THEN
  NFPSTART(NFPBLOCS)=1
  NFPEND  (NFPBLOCS)=NFPRGPL-NFPROMA*(NFPBLOCS-1)
  NFPBLOFF(NFPBLOCS)=NFPROMA*(NFPBLOCS-1)
ENDIF

IF (ALLOCATED(NFPSORT)) DEALLOCATE(NFPSORT)
ALLOCATE(NFPSORT(NFPROMA,NFPBLOCS))
IF (LTRACEFP) WRITE(NULOUT,CLFMT) 'NFPSORT   ',SIZE(NFPSORT),SHAPE(NFPSORT)
DO J=1,NFPRGPL
  IBLOC=(J-1)/NFPROMA+1
  IRANK=J-(IBLOC-1)*NFPROMA
  NFPSORT(IRANK,IBLOC)=J
ENDDO

!     ------------------------------------------------------------------

!*       3.  PRINT OUT FINAL VALUES
!            ----------------------

IF (LTRACEFP) THEN

  IF (LFPOSBUF) THEN
!   More statistics : buffers fill-up ratio :
    ZRFPRGPG=1.0_JPRB/REAL(NFPRGPG,JPRB)
    DO JROC=1,NPROC
      ZNUME(JROC)=100._JPRB*REAL(ILENROWS(JROC),JPRB)
      ZWORK(JROC)=ZNUME(JROC)*ZRFPRGPG
      ZDENO(JROC)=REAL(((ILENROWS(JROC)-1)/NFPROMA +1)*NFPROMA,JPRB)
    ENDDO
    DO JROC=1,NPROC
      SELECT CASE (ILENROWS(JROC))
      CASE (1:)
        ZFILL(JROC)=ZNUME(JROC)/ZDENO(JROC)
      CASE DEFAULT
        ZFILL(JROC)=-999._JPRB
      END SELECT
    ENDDO
    WRITE(NULOUT,*) ' (PROCESSOR  LENGHT  WORKING RATIO(%)  FILL-UP RATIO(%) )'
    WRITE(NULOUT,'('' # '',4I8)') &
     & (JROC,ILENROWS(JROC),NINT(ZWORK(JROC)),NINT(ZFILL(JROC)),JROC=1,NPROC)  
  ENDIF

  WRITE(NULOUT,'(A)') ' '
  WRITE(NULOUT,'('' MODULE YOMFPSC2 '')')
  WRITE(NULOUT,'('' NFPROMA = '',I6,'' NFPBLOCS = '',I6)') NFPROMA, NFPBLOCS
  WRITE(NULOUT,'('' (IBLOC NFPSTART NFPEND) '')')
  WRITE(NULOUT,'(4(1X,''('',I4,2I6,'')''))') &
   & (J,NFPSTART(J),NFPEND(J), J=1, NFPBLOCS)  

ENDIF

! -------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPSC2',1,ZHOOK_HANDLE)
END SUBROUTINE SUFPSC2
