SUBROUTINE CSSTBLD(YDGEOMETRY)

!**** *CSSTBLD*

!     PURPOSE.
!     --------
!       Creation of an FA file containing a reference sea surface temperature.

!**   INTERFACE.
!     ----------
!       CALL CSSTBLD

!     METHOD.
!     -------
!       Reading of an external SST field and interpolation over the required AAA domain
!         (the input field may be a NESDIS or OSTIA daily analysis).
!       Creation and filling of a FA output "clim" SST file.

!     EXTERNALS.
!     ----------
!       FAITOU FANDAR FAUTIF FACILE FAIENC FAIRME FACIES LFIMST ELECI INCLITC

!     AUTHORS.
!     --------
!       F. TAILLEFER    APRIL 2010  (from INCLITC)

!     MODIFICATIONS.
!     --------------
!       Y. Michel    06/12 : add option for explicit perturbation
!                    06/13 : add LELAM case
!       K. Yessad (July 2014): Move some variables.
!       O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!-------------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT, NULNAM, NINISH
USE YOMOPH0  , ONLY : CNMCA
USE YOMCT0   , ONLY : CNMEXP, LELAM
USE YOMRIP0  , ONLY : NINDAT, NSSSSS
USE YOMCLTC  , ONLY : NLONTC, NLATTC, NLONTCLK, NLATTCLK, LAKEFIELD,&
                     & LPERTSST, NSEEDSST, ZSIGMA_A_SST, ZSIGMA_A_SST_TH,&
                     & ZLENGTH_SCALE_SST, ZINFL_PERT_SST, ZGAMMA_HP, LLDEBUGPERTSST
USE YOMCLI   , ONLY : LGLOBE

!-------------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
INTEGER(KIND=JPIM) :: IDATEF(11),ILMO(12)

REAL(KIND=JPRB),ALLOCATABLE :: ZS(:),ZLSM(:),ZS2(:)

CHARACTER :: CLNOMF*12, CLNOMF2*16

INTEGER(KIND=JPIM) :: ILEN, INBARI, INBARP, INIMES, INIQ, INJQ, IUNIT,&
 & IREP, JI, JJ, IA1, IM1, IJ1, IA2, IM2, IJ2, IA3, IM3, IJ3, ID1, ID2, ICOUNT

REAL(KIND=JPRB) :: ZSEUIL,ZVALAND,ZVALMSK,ZLIMASK
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-------------------------------------------------------------------------------

#include "posnam.intfb.h"
#include "eleci.intfb.h"
#include "inclitc.intfb.h"
#include "updcal.intfb.h"
#include "abor1.intfb.h"
#include "namcltc.nam.h"

!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CSSTBLD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NDGLG=>YDDIM%NDGLG, NDGUNG=>YDDIM%NDGUNG, NDGUXG=>YDDIM%NDGUXG, &
 & NDLON=>YDDIM%NDLON, NDLUNG=>YDDIM%NDLUNG, NDLUXG=>YDDIM%NDLUXG)
!-------------------------------------------------------------------------------
!     1. READ NAMELIST.
!        -------------

NLONTC=360
NLATTC=180
LAKEFIELD=.FALSE.
NLONTCLK=1800
NLATTCLK=900
! By default, do not perturb SST
LPERTSST=.FALSE.
ZINFL_PERT_SST=1.0_JPRB
NSEEDSST=0
! Constants adapted from from Donlon et.al., 2012
ZSIGMA_A_SST=0.60_JPRB
ZSIGMA_A_SST_TH=2.00_JPRB
! WARNING: This lengthscale is specific to the correlation model of gen_corr_pert
IF (LELAM) THEN
  ZLENGTH_SCALE_SST=200.0E3_JPRB
ELSE
  ZLENGTH_SCALE_SST=250.0E3_JPRB
ENDIF

CALL POSNAM (NULNAM,'NAMCLTC')
READ (NULNAM,NAMCLTC)

WRITE (UNIT=NULOUT,&
 & FMT='(/,'' input main SST grid size : NLONTC = '',I4,''   NLATTC = '',I4)')&
 & NLONTC,NLATTC
WRITE (NULOUT,*) '    '
WRITE (NULOUT,*) ' second field for lakes updating : LAKEFIELD=',LAKEFIELD
IF (LAKEFIELD) WRITE (UNIT=NULOUT,&
 & FMT='(/,'' input second SST grid (for lakes) : NLONTCLK = '',I4,&
 & ''    NLATTCLK = '',I4)') NLONTCLK,NLATTCLK
IF (LPERTSST) THEN
  WRITE (NULOUT,*) 'LPERTSST -> EXPLICIT PERTURBATION OF SST VALUES WITH SEED=',NSEEDSST
  WRITE (NULOUT,'(A,F12.4,A,F12.4,A,F12.4)') 'LPERTSST -> LENGTHSCALE=',ZLENGTH_SCALE_SST,&
 & ' SIGMA_A=',ZSIGMA_A_SST, ' INFLATION FACTOR=',ZINFL_PERT_SST
  IF (ZLENGTH_SCALE_SST<0.0) CALL ABOR1('CSSTBLD: LENGTHSCALE IS NEGATIVE')
  IF (ZSIGMA_A_SST<0.0)  CALL ABOR1('CSSTBLD: SIGMA_A IS NEGATIVE')
  IF (ZSIGMA_A_SST_TH<ZSIGMA_A_SST)&
    & CALL ABOR1('CSSTBLD: THRESHOLD ON SIGMA_A IS LOWER THAN SIGMA_A')
ENDIF
!-------------------------------------------------------------------------------
!     2. SET INITIAL VALUES.
!        ------------------

LGLOBE=.TRUE.

IREP=0
INBARI=0
INIMES=1
INBARP=1
IUNIT=15
CLNOMF='ICMSH'//CNMEXP(1:4)//'SST'
CLNOMF2='ICMSH'//CNMEXP(1:4)//'INIT'

IF (LELAM) THEN
  INJQ=NDGUXG-NDGUNG+1
  INIQ=NDLUXG-NDLUNG+1
  ILEN=INIQ*INJQ
ELSE
  ILEN=NDGLG*NDLON
ENDIF

ALLOCATE(ZLSM(ILEN))
ALLOCATE(ZS(ILEN))
IF (LAKEFIELD) ALLOCATE(ZS2(ILEN))

ZLIMASK=0.5_JPRB

ZVALMSK=271.15_JPRB
ZVALAND=288.15_JPRB

ZSEUIL=350._JPRB

!-------------------------------------------------------------------------------
!     3. OUTPUT GRID LAND/SEA MASK READING.
!        ---------------------------------

! This field is read in the initial conditions FA file (climatology)

CALL FAITOU (IREP,NINISH,.TRUE.,CLNOMF2,'UNKNOWN',.TRUE.,.TRUE.,&
 & INIMES,INBARP,INBARI,'CADRE LECTURE   ')  
CALL LFIMST (IREP,NINISH,.FALSE.)
IF (LELAM) THEN
  CALL ELECI(YDGEOMETRY%YRDIM,IREP,NINISH,'SURF',0,'IND.TERREMER',ZLSM,NULOUT)
ELSE
  CALL FACILE (IREP,NINISH,'SURF',0,'IND.TERREMER',ZLSM,.FALSE.)
ENDIF
CALL FAIRME (IREP,NINISH,'UNKNOWN')

ZLSM(:)=1.0_JPRB-ZLSM(:)

!-------------------------------------------------------------------------------
!     4. INPUT DATA TREATMENT.
!        --------------------

!     4.1  Date control

OPEN(UNIT=3,FILE='sst.reference',FORM='UNFORMATTED')
READ(3) IA1,IM1,IJ1
CLOSE(3)

IF (LAKEFIELD) THEN
  OPEN(UNIT=4,FILE='sst.lake',FORM='UNFORMATTED')
  READ(4) IA2,IM2,IJ2
  CLOSE(4)
  IF (IA2/=IA1.OR.IM2/=IM1.OR.IJ2/=IJ1) THEN
    ID1=IA1*10000+IM1*100+IJ1
    ID2=IA2*10000+IM2*100+IJ2
    WRITE(NULOUT,*) '   '
    WRITE(NULOUT,*) ' dates file 1 and 2 are different :  ',ID1,ID2
!    10 days old authorized for the lake field
    CALL UPDCAL(IJ1,IM1,IA1,-10,IJ3,IM3,IA3,ILMO,99)
    ID1=IA3*10000+IM3*100+IJ3
    IF (ID1>ID2) THEN
      WRITE(NULOUT,*) '    file 2 is too old  --> no use of the second field'
      LAKEFIELD=.FALSE.
    ENDIF
  ENDIF
ENDIF

!     4.2  First field interpolation

IREP=1
CALL INCLITC(YDGEOMETRY,IREP,NLONTC,NLATTC,ILEN,ZLSM,ZS)

!     4.3  Second field interpolation and final SST updating

IF (LAKEFIELD) THEN
  ICOUNT=0
  IREP=2
  CALL INCLITC(YDGEOMETRY,IREP,NLONTCLK,NLATTCLK,ILEN,ZLSM,ZS2)
  DO JJ = 1,ILEN
    IF (ZS(JJ) > ZSEUIL .AND. ZS2(JJ) < ZSEUIL ) THEN
      ICOUNT=ICOUNT+1
      ZS(JJ)=ZS2(JJ)
    ENDIF
  ENDDO
  WRITE(NULOUT,*) '   '
  WRITE(NULOUT,*) '    final SST updating (borders/lakes) on ',ICOUNT,'points'
ENDIF

IF (ALLOCATED(ZS2)) DEALLOCATE(ZS2)

!     4.4  Final field last checking

IA2=0
DO JI = 1,ILEN
  IF (ZLSM(JI) < ZLIMASK) THEN
    ZS(JI)=ZVALAND
  ELSE
    IF (ZS(JI) > ZSEUIL) THEN
      IA2=IA2+1
      ZS(JI)=ZVALMSK
    ENDIF
  ENDIF
ENDDO

IF (ALLOCATED(ZLSM)) DEALLOCATE(ZLSM)

WRITE(NULOUT,*) '  '
WRITE(NULOUT,*) '  les points sur continent sont forces a 15 degres Celsius '
WRITE(NULOUT,*) '    et',IA2,'points indefinis sur mer forces a -2 degres Celsius '

!-------------------------------------------------------------------------------
!     5. OUTPUT FILE WRITING.
!        -------------------

!     5.1 File creation

CALL FAITOU (IREP,IUNIT,.TRUE.,CLNOMF,'NEW',.TRUE.,.TRUE.,INIMES,&
 & INBARP,INBARI,CNMCA)  
CALL LFIMST (IREP,IUNIT,.FALSE.)
CALL FAUTIF (IREP,IUNIT,'REFERENCE SST')

!     5.2 Date setting

WRITE(NULOUT,'(/,''  date of the model: '',I8,I8)') NINDAT,NSSSSS
WRITE(NULOUT,'(''  date of the data:  '',I4,I2.2,I2.2,/)') IA1,IM1,IJ1
IDATEF(1)= IA1
IDATEF(2)= IM1
IDATEF(3)= IJ1
IDATEF(4)=0
IDATEF(5)=0
IDATEF(6)=1
IDATEF(7:11)=0
CALL FANDAR (IREP,IUNIT,IDATEF)

!     5.3 Field writing

IF (LELAM) THEN
  IA1=0
  IM1=0
  ALLOCATE(ZS2(NDLON*NDGLG))
  DO JJ=1,NDGUXG
    ZSEUIL=0._JPRB
    DO JI=1,NDLUXG
      IA1=IA1+1
      IM1=IM1+1
      ZS2(IA1)=ZS(IM1)
      ZSEUIL=ZSEUIL+ZS(IM1)
    ENDDO
    ZSEUIL=ZSEUIL/FLOAT(NDLUXG)
    DO JI=NDLUXG+1,NDLON
      IA1=IA1+1
      ZS2(IA1)=ZSEUIL
    ENDDO
  ENDDO
  DO JJ=NDGUXG+1,NDGLG
    DO JI=1,NDLON
      IA1=IA1+1
      ZS2(IA1)=ZSEUIL
    ENDDO
  ENDDO
  CALL FAIENC (IREP,IUNIT,'SURF',0,'SST.CLIM.',ZS2,.FALSE.)
ELSE
  CALL FAIENC (IREP,IUNIT,'SURF',0,'SST.CLIM.',ZS,.FALSE.)
ENDIF

CALL FAIRME (IREP,IUNIT,'UNKNOWN')

WRITE(NULOUT,*) ' END of configuration 931 '
WRITE(NULOUT,*) '    '

!-------------------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CSSTBLD',1,ZHOOK_HANDLE)
END SUBROUTINE CSSTBLD
