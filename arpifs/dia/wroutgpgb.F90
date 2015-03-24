SUBROUTINE WROUTGPGB(PGGFLD,KGPTOT,KGGMAX,KGRIBIO,&
 & CDLEVTYPE,CDMODE,KRESOL)

!**** *WROUTGPGB* - GRIB codes and writes out grid-point fields

!     Purpose.
!     --------
!     Write out gridpoint fields in GRIB

!**   Interface.
!     ----------
!        *CALL* *WROUTGPGB*(...)

!        Explicit arguments : PGGFLD  - fields to be written out   
!        -------------------- KGPTOT  - number of gridpoints on your proc.
!                             KGGMAX  - number of fields to write out
!                             KGRIBIO - help array for GRIB coding
!                             CDLEVTYPE - type of level for fields
!                             CDMODE - mode to open files 

!        Implicit arguments :      
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.    - PRGRIBENC - modify GRIB headers, output resolution
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*
!       Original : 01-12-14 Adapted from WR****

!     Modifications.
!     --------------
!       J.Hague(IBM)/M.Hamrud 15-03-02  - Improvements in message passing
!       P.Towers 13-11-02 - Fixes for fewer writers than gatherers
!       John Hague : 13-01-03 WAIT if NPROC=1
!       P.Towers 23-04-03 - Added ISETFIELDCOUNTFDB logic
!       M.Hamrud      01-Oct-2003 CY28 Cleaning
!       M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!       M.Hamrud      01-Dec-2005 Generalized IO scheme
!       R. El Khatib : 01-Mar-2012 LFPOS => LECFPOS
!       T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!       K. Yessad (July 2014): Move some variables.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LECFPOS, NFPOS
USE YOMFPCT0 , ONLY : NFPCT0
USE YOMFPC   , ONLY : CFPFMT
USE YOMCT3   , ONLY : NSTEP
USE YOMGRIB  , ONLY : NSTEPLPP  
USE YOMOPH   , ONLY : YROPH
USE YOMMP0   , ONLY : NOUTTYPE, NPROC
USE YOMRIP   , ONLY : YRRIP
USE YOMVAR   , ONLY : LTWINC, NSIM4D, MBGVEC, LTWBGV
USE IOSTREAM_MIX , ONLY : SETUP_IOSTREAM, SETUP_IOREQUEST, IO_PUT, &
 & CLOSE_IOSTREAM, TYPE_IOSTREAM , TYPE_IOREQUEST, Y_IOSTREAM_FDB,&
 & CLOSE_IOREQUEST
USE MPL_MODULE , ONLY : MPL_ALLREDUCE

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KGPTOT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGGMAX 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGGFLD(KGPTOT,KGGMAX) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGRIBIO(2,KGGMAX) 
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDLEVTYPE 
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDMODE
INTEGER(KIND=JPIM),INTENT(IN)    :: KRESOL

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IINC, IMTS
CHARACTER :: CLEVT*3
CHARACTER :: CLR1*5,CLR2*4,CLR1INC*4
CHARACTER :: CLR3*5,CLR4*5,CLR5*5  !KPP CLR5
CHARACTER :: CLFNGG*30
CHARACTER :: CLFNUA*30
CHARACTER :: CLFNOC*30  !KPP
CHARACTER :: CLFN*30
CHARACTER :: CLFBGV*30

TYPE(TYPE_IOSTREAM) :: YL_IOSTREAM
TYPE(TYPE_IOREQUEST) :: YL_IOREQUEST

REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZGGFLD(KGPTOT,KGGMAX,1)
LOGICAL :: LLFPDIST 

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WROUTGPGB',0,ZHOOK_HANDLE)
ASSOCIATE(CFNBGV=>YROPH%CFNBGV, CFNGG=>YROPH%CFNGG, CFNINGG=>YROPH%CFNINGG, &
 & LINC=>YROPH%LINC, &
 & TSTEP=>YRRIP%TSTEP)
!     ------------------------------------------------------------------

!  PREPARATIONS

ZGGFLD(:,:,1)=PGGFLD(:,:)
IF(CDLEVTYPE == 'm') THEN
  CLEVT='ML'
ELSEIF(CDLEVTYPE == 'p') THEN
  CLEVT='PL'
ELSEIF(CDLEVTYPE == 'v') THEN
  CLEVT='PV'
ELSEIF(CDLEVTYPE == 't') THEN
  CLEVT='TH'
ELSEIF(CDLEVTYPE == 's') THEN
  CLEVT='SFC'
ELSEIF(CDLEVTYPE == 'o') THEN  !KPP
  CLEVT='OML'                  !KPP
ELSE
  CALL ABOR1('WROUTGPGB:UNKNOWN LEVEL TYPE')
ENDIF


! CREATE FILENAMES AND/OR PREPARE FOR WRITING

IF(NOUTTYPE /= 2) THEN  ! Not writing to FDB

  CLFNGG = ' '
  CLR1 = YROPH%CFNGG(1:5)
  IF (LTWINC) CLR1INC = YROPH%CFNINGG(1:4)
  CLR2 = YROPH%CFNGG(6:9)
  CLR3 = 'ICMFP'
  CLR4 = 'ICMUA'
  CLR5 = 'ICMOC'   !KPP
  IF (LINC) THEN
    IINC = NINT(REAL(NSTEP,JPRB)*TSTEP/3600._JPRB)
  ELSE
    IINC = NSTEP
  ENDIF

  IF (NSTEP < 0) THEN
    IF (LECFPOS) THEN
      IF( NFPCT0 < 0 ) THEN
        WRITE(CLFNGG,'(A5,A4,I5.4)') CLR3,CLR2,NSTEP
      ELSE
        WRITE(CLFNGG,'(A5,A4,I5.4)') CLR1,CLR2,NSTEP
        WRITE(CLFNUA,'(A5,A4,I5.4)') CLR4,CLR2,NSTEP
      ENDIF
    ELSE
      WRITE(CLFNGG,'(A5,A4,I5.4)') CLR1,CLR2,NSTEP
    ENDIF
    WRITE(CLFNOC,'(A5,A4,I5.4)') CLR5,CLR2,NSTEP      !KPP  
  ELSE
    IF (LECFPOS .AND. NFPCT0 < 0) THEN
        WRITE(CLFNGG,'(A5,A4,''+'',I6.6)') CLR3,CLR2,IINC
    ELSE
      IF(LTWINC) THEN
        IMTS = NINT(REAL(NSTEP,JPRB)*TSTEP/60._JPRB)
        IINC = (IMTS/60)*100+MOD(IMTS,60)
        WRITE(CLFNGG,'(A4,A4,I3.3,''+'',I6.6)') CLR1INC,CLR2,NSIM4D,IINC
      ELSE
        WRITE(CLFNGG,'(A5,A4,''+'',I6.6)') CLR1,CLR2,IINC
      ENDIF
      WRITE(CLFNUA,'(A5,A4,''+'',I6.6)') CLR4,CLR2,IINC
    ENDIF
    WRITE(CLFNOC,'(A5,A4,''+'',I6.6)') CLR5,CLR2,IINC      !KPP  
  ENDIF

  IF( LECFPOS .AND. (NFPCT0 == 0 .OR. NFPOS == 2) )  THEN
    IF(CLEVT == 'SFC') THEN
      CLFN = CLFNGG
    ELSE
      CLFN = CLFNUA
    ENDIF
  ELSE
    CLFN = CLFNGG
  ENDIF

  IF(CLEVT == 'OML') THEN    !KPP
    CLFN = CLFNOC            !KPP
  ENDIF                      !KPP

ENDIF

IF(LTWBGV) THEN
  CLFBGV=CFNBGV
  WRITE(CLFBGV(7:),'(I3.3)') MBGVEC
  WRITE(CLFBGV(1:2),'(A2)') 'UA'
  CLFN=CLFBGV
ENDIF

LLFPDIST=LECFPOS .AND. CFPFMT == 'GAUSS' 
CALL SETUP_IOREQUEST(YL_IOREQUEST,'GRIDPOINT_FIELDS',LDGRIB=.TRUE.,KRESOL=KRESOL,&
 & KGRIB2D=KGRIBIO(1,:),KLEVS2D=KGRIBIO(2,:),CDLEVTYPE=CLEVT,&
 & LDFPDIST=LLFPDIST)
IF(NOUTTYPE == 2) THEN
  CALL IO_PUT(Y_IOSTREAM_FDB,YL_IOREQUEST,PR3=ZGGFLD)
ELSE
  CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(CLFN),CDMODE=CDMODE,KIOMASTER=1)
  CALL IO_PUT(YL_IOSTREAM,YL_IOREQUEST,PR3=ZGGFLD)
  CALL CLOSE_IOSTREAM(YL_IOSTREAM)
ENDIF
 
CALL CLOSE_IOREQUEST(YL_IOREQUEST)

!Make sure everyone knows when a surface parameter was last postprocessed
IF(NPROC > 1 .AND. CLEVT == 'SFC') THEN
  CALL MPL_ALLREDUCE(NSTEPLPP(:,2),'MAX',CDSTRING='WROUTGPGB:')
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('WROUTGPGB',1,ZHOOK_HANDLE)
END SUBROUTINE WROUTGPGB
