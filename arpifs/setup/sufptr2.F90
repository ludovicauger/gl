SUBROUTINE SUFPTR2


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMAFN   , ONLY : CNACOT   ,CNDPAT   ,TFP_FIS  ,CNLSM    ,CNSDOG   ,&
           &CNRDST   ,CNST     ,CNSD     ,CNSSW    ,CNHV     ,CNFSSW   ,&
           &CNPADOU  ,CNPADOV  ,CNX2T    ,CNXX2T   ,CNXN2T   ,CNPSRHU  ,&
           &CNX10U   ,CNX10V   ,CNXGUST  ,CNXUGST  ,CNXVGST  ,CNX10FF  ,&
           &CNST     ,CNX2RH   ,TFP_SP   ,TFP_LNSP ,TFP_WWS  ,TFP_UCLS ,&
           &TFP_VCLS ,TFP_TCLS ,TFP_QCLS ,TFP_RCLS ,TFP_FCLS ,TFP_TX   ,&
           &TFP_TN   ,TFP_CAPE ,TFP_CIEN ,TFP_UGST ,TFP_VGST ,TFP_FGST ,&
           &TFP_HT0B ,TFP_PT0B ,TFP_HTPW ,TFP_HUX  ,TFP_HUN  ,CNX2RH   ,&
           &CNXX2HU  ,CNXN2HU  ,TFP_HT1B ,TFP_PT1B
USE YOMFPC   , ONLY : CFPPHY   ,NFPPHY   ,CFPXFU   ,NFPXFU   ,CFP2DF   ,&
           &NFP2DF   ,NFP3H    ,NFP3S    ,LTRACEFP ,NFPCLI   ,RFP3H    ,&
           &CFPFMT   ,NFPCAPE  ,NFPLAKE
USE YOMFPG   , ONLY : LFPOSHOR ,LFPEZO
USE PTRFPB2  , ONLY : NFPVT0   ,CFPVT0   ,MATS0    ,MATSI    ,MAHS0    ,&
           &MASDO    ,MADOU    ,MADOV    ,MAACT    ,MAFIS    ,MASD0    ,&
           &MASW0    ,MASF0    ,MAHV0    ,MASR0    ,MAT2M    ,MAU2M    ,&
           &MAV2M    ,MAUGU    ,MAVGU    ,MATXI    ,MATNI    ,MAQ2M    ,&
           &MATR0    ,MAHNI    ,MAHXI
USE YOMPHY   , ONLY : LMPHYS
USE YOEPHY   , ONLY : LEPHYS

#ifdef DOC

!**** *SUFPTR2*  - POST-PROCESSING SETUP POINTERS OF BUFFER #2 -

!     PURPOSE.
!     --------
!        To compute the number of fields in auxilary fullpos buffer and 
!        their descriptors

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPTR2*

!        EXPLICIT ARGUMENTS
!        ------------------
!        NONE

!        IMPLICIT ARGUMENTS
!        ------------------
!        See modules above

!     METHOD.
!     -------
!        SEE DOCUMENTATION ABOUT FULL-POS.
!        NB : the auxilary buffer will help for the post-processing of physical 
!        fields and dynamic fields on surface-dependent levels (height, eta). 
!        The auxilary buffer must contain all the fields needed for itself !

!     EXTERNALS.
!     ----------
!        NONE.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        Original : 98-10-08 from SUFPSC2B
!        R. El Khatib,W. Owcarz : 00-04-20 - descriptor array + new fields
!     R. El Khatib : 00-07-24 MAT2M (debug Tx - Tn)
!        D.Dent :   00-01-10 control prints with LTRACEFP
!     R. El Khatib : 01-01-05 plug-in FPCICA
!     R. El Khatib : 01-04-23 MAQ2M -> relative moisture ; HUn,HUx
!     R. El Khatib : 01-06-14 Interpolated Ts+alt.corr for iso-0 & NFPLAKE
!        R. El Khatib : 02-09-04 Iso -10 Celsius
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


INTEGER_M :: JFLD

LOGICAL :: LLDYPP ! Surface-dependent vertical post-processing is expected
LOGICAL :: LLTS   ! Physical surface temperature requested
LOGICAL :: LLTCLS ! Physical PBL temperature requested
LOGICAL :: LLRHCLS! Physical PBL relative moisture requested
LOGICAL :: LLRHSRF! Surface relative moisture requested
LOGICAL :: LLORO  ! Interpolated orography requested for physical fields
LOGICAL :: LLPBL  ! Recomputation of PBL fields
LOGICAL :: LLCAPE ! Computation of cape
LOGICAL :: LLDY2D ! any dynamical surface-dependant 2D-fields

!     ------------------------------------------------------------------

!*       1.    PRELIMINAR CONTROLS
!              -------------------

MATS0 = 0
MATSI = 0
MAHS0 = 0
MASDO = 0
MADOU = 0
MADOV = 0
MAACT = 0
MAFIS = 0
MASD0 = 0
MASW0 = 0
MASF0 = 0
MAHV0 = 0
MASR0 = 0
MATR0 = 0
MAT2M = 0
MAU2M = 0
MAV2M = 0
MAUGU = 0
MAVGU = 0
MATXI = 0
MATNI = 0
MAHXI = 0
MAHNI = 0

!*       2.  COMPUTE MAIN LOGICAL KEYS
!            -------------------------

LLCAPE=.FALSE.
DO JFLD=1,NFP2DF
  IF (CFP2DF(JFLD)==TFP_CAPE%CLNAME.OR.CFP2DF(JFLD)==TFP_CIEN%CLNAME) THEN
    LLCAPE=.TRUE.
    EXIT
  ENDIF
ENDDO

LLPBL=LLCAPE.AND.(NFPCAPE==3.OR.NFPCAPE==4)
DO JFLD=1,NFP2DF
  IF (CFP2DF(JFLD)==TFP_UCLS%CLNAME .OR. &
   &CFP2DF(JFLD)==TFP_VCLS%CLNAME .OR. &
   &CFP2DF(JFLD)==TFP_TCLS%CLNAME .OR. &
   &CFP2DF(JFLD)==TFP_QCLS%CLNAME .OR. &
   &CFP2DF(JFLD)==TFP_RCLS%CLNAME .OR. &
   &CFP2DF(JFLD)==TFP_TX%CLNAME .OR. &
   &CFP2DF(JFLD)==TFP_TN%CLNAME .OR. &
   &CFP2DF(JFLD)==TFP_HUX%CLNAME .OR. &
   &CFP2DF(JFLD)==TFP_HUN%CLNAME .OR. &
   &CFP2DF(JFLD)==TFP_UGST%CLNAME .OR. &
   &CFP2DF(JFLD)==TFP_VGST%CLNAME .OR. &
   &CFP2DF(JFLD)==TFP_FGST%CLNAME .OR. &
   &CFP2DF(JFLD)==TFP_FCLS%CLNAME ) THEN
    IF (LMPHYS) THEN
      IF (CFPFMT == 'MODEL' .OR. NFPCLI >= 3) THEN
        LLPBL=.TRUE.
        EXIT
      ELSE
        CALL ABOR1('SUFPTR2 : PBL POST-PROCESSING NEEDS NFPCLI=3')
      ENDIF
    ELSE
      CALL ABOR1('SUFPTR2 : PBL POST-PROCESSING NEEDS LMPHYS=.TRUE.')
    ENDIF
  ENDIF
ENDDO

LLDY2D=.FALSE.
DO JFLD=1,NFP2DF
  IF (CFP2DF(JFLD)==TFP_SP%CLNAME .OR. &
   &CFP2DF(JFLD)==TFP_LNSP%CLNAME .OR. &
   &CFP2DF(JFLD)==TFP_WWS%CLNAME  .OR. &
   &CFP2DF(JFLD)==TFP_PT0B%CLNAME .OR. &
   &CFP2DF(JFLD)==TFP_HT0B%CLNAME .OR. &
   &CFP2DF(JFLD)==TFP_PT1B%CLNAME .OR. &
   &CFP2DF(JFLD)==TFP_HT1B%CLNAME .OR. &
   &CFP2DF(JFLD)==TFP_HTPW%CLNAME ) THEN
    LLDY2D=.TRUE.
    EXIT
  ENDIF
ENDDO

IF (CFPFMT /= 'MODEL') THEN
  LLDYPP = (MAX(NFP3H,NFP3S) > 0).OR.LLDY2D.OR.LLPBL.OR.LLCAPE
ELSE
  LLDYPP = .FALSE.
ENDIF

!*       2.  COMPUTE POINTERS, DESCRIPTORS & AND RESULTING DIMENSION
!            -------------------------------------------------------

NFPVT0=0

!        2.1 Orography

! Interpolated orography needed for surface-dependent vertical post-processing
IF (LLDYPP) THEN
  NFPVT0=NFPVT0+1
  MAFIS=NFPVT0
  CFPVT0(NFPVT0)=TFP_FIS%CLNAME
ENDIF

!        2.2 Surface physical fields

IF (LMPHYS.OR.LEPHYS) THEN

!        2.2.1 Climatology fields

! Interpolated land-sea mask needed for any correction on surface fields
  IF (NFPCLI == 0 .AND. (LFPOSHOR.OR.LFPEZO)) THEN
    NFPVT0=NFPVT0+1
    MAACT=NFPVT0
    CFPVT0(NFPVT0)=CNLSM
  ENDIF

! if no climatology, anisotropy and direction of topography are computed
! from the vector "anisotropy"
  IF (NFPCLI <= 1 .AND. (LFPOSHOR.OR.LFPEZO)) THEN
    DO JFLD=1,NFPPHY
      IF (CFPPHY(JFLD)==CNDPAT .OR. CFPPHY(JFLD)==CNACOT) THEN
        NFPVT0=NFPVT0+1
        MASDO=NFPVT0
        CFPVT0(NFPVT0)=CNSDOG
        NFPVT0=NFPVT0+1
        MADOU=NFPVT0
        CFPVT0(NFPVT0)=CNPADOU
        NFPVT0=NFPVT0+1
        MADOV=NFPVT0
        CFPVT0(NFPVT0)=CNPADOV
        EXIT
      ENDIF
    ENDDO
  ENDIF

!        2.2.1 Pronostic fields

! Interpolated surface temperature is needed for surface-dependent 
! vertical interpolations and lake option
  IF (LLDYPP.OR.(NFPLAKE == -1)) THEN
    NFPVT0=NFPVT0+1
    MATSI=NFPVT0
    CFPVT0(NFPVT0)=CNRDST
  ENDIF

! Cls temperature needed for XFU extreme temperatures and sometimes CAPE
  LLTCLS=(LLCAPE.AND.NFPCAPE==4)
  IF (NFPCLI > 0 .OR. LFPOSHOR .OR. LFPEZO) THEN
    DO JFLD=1,NFPXFU
      IF (CFPXFU(JFLD)==CNXX2T.OR.CFPXFU(JFLD)==CNXN2T) THEN
        LLTCLS=.TRUE.
      ENDIF
    ENDDO
  ENDIF
  IF (LLTCLS) THEN
    NFPVT0=NFPVT0+1
    MAT2M=NFPVT0
    CFPVT0(NFPVT0)=CNX2T
  ENDIF

! Cls relative moisture needed for XFU extreme moistures and CAPE sometimes
  LLRHCLS=(LLCAPE.AND.NFPCAPE==4)
  IF (NFPCLI > 0 .OR. LFPOSHOR .OR. LFPEZO) THEN
    DO JFLD=1,NFPXFU
      IF (CFPXFU(JFLD)==CNXX2HU.OR.CFPXFU(JFLD)==CNXN2HU) THEN
        LLRHCLS=.TRUE.
      ENDIF
    ENDDO
  ENDIF
  IF (LLRHCLS) THEN
    NFPVT0=NFPVT0+1
    MAQ2M=NFPVT0
    CFPVT0(NFPVT0)=CNX2RH
  ENDIF

! Output surface temperature is needed for surface-dependent 
! vertical interpolations
  LLTS=LLDYPP.OR.LLTCLS
! Output surface temperature is needed for several surface fields :
  IF (NFPCLI > 0 .OR. LFPOSHOR .OR. LFPEZO) THEN
!   Surface temperature needed for snow depth correction
    DO JFLD=1,NFPPHY
      IF (CFPPHY(JFLD)==CNSD) THEN
        LLTS=.TRUE.
        EXIT
      ENDIF
    ENDDO
!   Surface temperature needed for cls temperature
    DO JFLD=1,NFPXFU
      IF (CFPXFU(JFLD)==CNX2T) THEN
        LLTS=.TRUE.
        EXIT
      ENDIF
    ENDDO
  ENDIF
  IF (LLTS) THEN
    NFPVT0=NFPVT0+1
    MATS0=NFPVT0
    CFPVT0(NFPVT0)=CNST
  ENDIF

! Interpolated orography may be needed for surface temperature :
  IF (.NOT.LLDYPP) THEN
    LLORO=.FALSE.
    IF (LMPHYS .AND. (NFPCLI == 1 .OR. NFPLAKE == -1) .AND. &
     &(LFPOSHOR.OR.LFPEZO)) THEN
      DO JFLD=1,NFPPHY
        IF (CFPPHY(JFLD)==CNST) THEN
          LLORO=.TRUE.
          EXIT
        ENDIF
      ENDDO
      DO JFLD=1,NFPVT0
        IF (CFPVT0(JFLD)==CNST) THEN
          LLORO=.TRUE.
          EXIT
        ENDIF
      ENDDO
    ENDIF
    IF (LLORO) THEN
      NFPVT0=NFPVT0+1
      MAFIS=NFPVT0
      CFPVT0(NFPVT0)=TFP_FIS%CLNAME
    ENDIF
  ENDIF

! Cls wind intensity is computed from the components
  DO JFLD=1,NFPXFU
    IF (CFPXFU(JFLD)==CNX10FF) THEN
      NFPVT0=NFPVT0+1
      MAU2M=NFPVT0 
      CFPVT0(NFPVT0)=CNX10U
      NFPVT0=NFPVT0+1
      MAV2M=NFPVT0 
      CFPVT0(NFPVT0)=CNX10V
      EXIT
    ENDIF
  ENDDO

! Gusts intensity is computed from the components
  DO JFLD=1,NFPXFU
    IF (CFPXFU(JFLD)==CNXGUST) THEN
      NFPVT0=NFPVT0+1
      MAUGU=NFPVT0 
      CFPVT0(NFPVT0)=CNXUGST
      NFPVT0=NFPVT0+1
      MAVGU=NFPVT0 
      CFPVT0(NFPVT0)=CNXVGST
      EXIT
    ENDIF
  ENDDO

! Surface relative moisture needed for cls relative moisture
  LLRHSRF=LLRHCLS
  IF (NFPCLI > 0 .OR. LFPOSHOR .OR. LFPEZO) THEN
    DO JFLD=1,NFPXFU
      IF (CFPXFU(JFLD)==CNX2RH) THEN
        LLRHSRF=.TRUE.
        EXIT
      ENDIF
    ENDDO
  ENDIF
  IF (LLRHSRF) THEN
    NFPVT0=NFPVT0+1
    MAHS0=NFPVT0 
    CFPVT0(NFPVT0)=CNPSRHU
  ENDIF

! Advanced PBL post-processing for U,V,T,Q & HU :
  IF (LLPBL) THEN
!   Model snow depth :
    NFPVT0=NFPVT0+1
    MASD0=NFPVT0
    CFPVT0(NFPVT0)=CNSD
!   Model surface water content :
    NFPVT0=NFPVT0+1
    MASW0=NFPVT0
    CFPVT0(NFPVT0)=CNSSW
!   Interpolated dynamic surface roughness length :
    NFPVT0=NFPVT0+1
    MASR0=NFPVT0
    CFPVT0(NFPVT0)='INTSURFZ0.FOIS.G'
!   Resistance to evapotranspiration : 
    NFPVT0=NFPVT0+1
    MAHV0=NFPVT0
    CFPVT0(NFPVT0)=CNHV
!   Interpolated thermal surface roughness length :
    NFPVT0=NFPVT0+1
    MATR0=NFPVT0
    CFPVT0(NFPVT0)='INTSURFGZ0.THERM'
!   surface frost
    NFPVT0=NFPVT0+1
    MASF0=NFPVT0
    CFPVT0(NFPVT0)=CNFSSW
  ENDIF
  DO JFLD=1,NFP2DF
    IF (CFP2DF(JFLD)==TFP_TX%CLNAME) THEN
!     Increment to maxi temperature :
      NFPVT0=NFPVT0+1
      MATXI=NFPVT0
      CFPVT0(NFPVT0)='SURFINCREMENT.TX'
      EXIT
    ENDIF
  ENDDO
  DO JFLD=1,NFP2DF
    IF (CFP2DF(JFLD)==TFP_TN%CLNAME) THEN
!     Increment to mini temperature :
      NFPVT0=NFPVT0+1
      MATNI=NFPVT0
      CFPVT0(NFPVT0)='SURFINCREMENT.TN'
      EXIT
    ENDIF
  ENDDO
  DO JFLD=1,NFP2DF
    IF (CFP2DF(JFLD)==TFP_HUX%CLNAME) THEN
!     Increment to maxi temperature :
      NFPVT0=NFPVT0+1
      MAHXI=NFPVT0
      CFPVT0(NFPVT0)='SURFINCREMENT.HX'
      EXIT
    ENDIF
  ENDDO
  DO JFLD=1,NFP2DF
    IF (CFP2DF(JFLD)==TFP_HUN%CLNAME) THEN
!     Increment to mini temperature :
      NFPVT0=NFPVT0+1
      MAHNI=NFPVT0
      CFPVT0(NFPVT0)='SURFINCREMENT.HN'
      EXIT
    ENDIF
  ENDDO

ENDIF

NFPVT0=NFPVT0


!*       3.  PRINT OUT FINAL VALUES
!            ----------------------

IF(LTRACEFP) THEN
  WRITE(UNIT=NULOUT,FMT='(A)') ' '
  WRITE(NULOUT,'('' MODULE PTRFPB2 '')')
  WRITE(NULOUT,'('' NFPVT0 = '',I2 &
   &,'' MATS0 = '',I4,'' MAHS0 = '',I4,'' MATSI = '',I4,'' MASDO = '',I4 &
   &,'' MADOU = '',I4,'' MADOV = '',I4,'' MAACT = '',I4,'' MAFIS = '',I4 &
   &,'' MASD0 = '',I4,'' MASW0 = '',I4,'' MASF0 = '',I4,'' MAHV0 = '',I4 &
   &,'' MASR0 = '',I4,'' MAT2M = '',I4,'' MAU2M = '',I4,'' MAV2M = '',I4 &
   &,'' MAUGU = '',I4,'' MAVGU = '',I4,'' MATXI = '',I4,'' MATNI = '',I4 &
   &,'' MATR0 = '',I4,'' MAHXI = '',I4,'' MAHNI = '',I4 &
   &)') NFPVT0,&
   &MATS0,MAHS0,MATSI,MASDO,MADOU,MADOV,MAACT,MAFIS,MASD0,MASW0,MASF0,MAHV0,&
   &MASR0,MAT2M,MAU2M,MAV2M,MAUGU,MAVGU,MATXI,MATNI,MATR0,MAHXI,MAHNI
  IF (NFPVT0 > 0) THEN
    WRITE(UNIT=NULOUT,FMT='('' (JF CFPVT0 )'')')
    WRITE(UNIT=NULOUT,FMT='(6('' ('',I2,1X,A16,'')''))')&
     &(JFLD, CFPVT0(JFLD), JFLD=1,NFPVT0)
  ENDIF
ENDIF

RETURN
END SUBROUTINE SUFPTR2
