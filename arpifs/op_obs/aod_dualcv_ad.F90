SUBROUTINE AOD_DUALCV_AD&
 & (YDDIMV, KDLEN  , KLEN  , KMXCOUNT, &
 & PQF, PTF, PPRESH, PPRESF,&
 & YDGEMSPROF,&
 & PQF5, PTF5, PPRESH5, PPRESF5,&
 & YDGEMSPROF5,&
 &   PAEROD_HAT)

!*** *AOD_DUALCV_AD* Adjoint Operator routine for aerosol optical depth observations.

!**   INTERFACE.
!     ----------
!          *AOD_DUALCV_AD* IS CALLED FROM *HOPAD*.
!     CALL AOD_DUALCV_AD(KDLEN,ILEN,IMXCOUNT,ZQF, ZTF, ZPRESH, ZPRESF, YDGEMSPROF,
!                  ZQF5, ZTF5, ZPRESH5, ZPRESF5, ZLS5, ZAERF5, ZXPP)
!     WHERE KDLEN      = First dimension: Max number of observations, this set (INPUT)
!           KLEN       = Number of aerosol optical depth obs (INPUT)
!           IMXCOUNT   = Number of channels (INPUT)
!           ZQF       =  Perturb in specific humidity at observation points, model levels (INPUT)
!           ZTF       =  Perturb in temperature at observation points, model levels (INPUT)
!           ZPRESH,ZPRESF = Perturb in Half/Full level pressure values at obs points, model levels (INPUT)
!           YDGEMSPROF  =  GEMS arrays containing perturb in aerosol mixing ratios (INOUT)
!           ZQF5       =  Specific humidity at observation points, model levels (INPUT)
!           ZTF5       =  Temperature at observation points, model levels (INPUT)
!           ZPRESH5,ZPRESF5 =   Half/Full level pressure values at obs points, model levels (INPUT)
!           YDGEMSPROF5     = GEMS arrays containing aerosol mixing ratios (INPUT)

!           ZXPP       = Aerosol optical depth at different wavelengths (OUTPUT)



!**   AUTHOR.
!     -------
!        ANGELA BENEDETTI        *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2005-06-17

!     PURPOSE.
!     --------
!     - derive adjoint aerosol optical thickness from profiles of mass mixing ratio 

! Optical properties in su_aerop.F90 avaliable at following wavelenghts
! (340)355(380)400 440 469 500 532 550 645 670 800 858 865(1020)1064 1240 1640 2130
! corresponding IWAVL
!   1   2   3   4   5   6   7   8   9  10   11  12  13  14  15  16   17    18   19
!                      ---         ---     ---         ---           ---- ---- ---- MODIS
!              ***                             ***                                  SEVIRI
!  ---     ---     xxx     ---             xxx         xxx xxxx                     AERONET
!      000                     000                               000                EARLINET/CALIPSO
!

!     'MODIS Channels' (channels from other instruments can be added)
!      -         470 nm, 550 nm, 660 nm, 870 nm, 1240 nm, 1630 nm, 2130 nm
! Corresponding IWAVL
!      IWAVL = [ 6, 9, 11, 14, 17, 18, 19]
! **** DEPENDS ON J.-J.'s choice of numbering in su_aerop.F90 !!!!!! CHECK PERIODICALLY !!!
! O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!-----------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOM_YGFL , ONLY : YGFL
USE YOMDB
USE YOMCST   , ONLY : RG
USE YOMLUN   , ONLY : NULERR
USE YOEAEROP , ONLY : ALF_SU, ALF_OM, ALF_DD, ALF_SS, ALF_BC
USE YOEAERSNK, ONLY : YREAERSNK
USE YOEAERSRC, ONLY : YREAERSRC
USE TYPE_GEMS_PROFILES, ONLY : TYPE_GEMSPROF

IMPLICIT NONE

!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN, KLEN, KMXCOUNT

REAL(KIND=JPRB)   ,INTENT(IN)    :: PPRESH5(KDLEN,0:YDDIMV%NFLEVG) ! PRESSURE ON HALF LEVELS FROM TRAJ
REAL(KIND=JPRB)   ,INTENT(IN)    :: PPRESF5(KDLEN,YDDIMV%NFLEVG)   ! PRESSURE ON FULL LEVELS FROM TRAJ
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTF5(KDLEN,0:YDDIMV%NFLEVG)    ! temperature FROM TRAJ
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQF5(KDLEN,0:YDDIMV%NFLEVG)    ! specific humidity FROM TRAJ

REAL(KIND=JPRB)   ,INTENT(INOUT) :: PPRESH(KDLEN,0:YDDIMV%NFLEVG) ! perturbation on PRESSURE ON HALF LEVELS
REAL(KIND=JPRB)   ,INTENT(IN) :: PPRESF(KDLEN,YDDIMV%NFLEVG) !  " "    PRESSURE ON FULL LEVELS
REAL(KIND=JPRB)   ,INTENT(IN) :: PTF(KDLEN,YDDIMV%NFLEVG)    !  " "    temperature
REAL(KIND=JPRB)   ,INTENT(IN) :: PQF(KDLEN,YDDIMV%NFLEVG)    !  " "    specific humidity

TYPE (TYPE_GEMSPROF)   ,INTENT(IN) :: YDGEMSPROF5(KDLEN,YGFL%NGEMS)
TYPE (TYPE_GEMSPROF)   ,INTENT(INOUT) :: YDGEMSPROF(KDLEN,YGFL%NGEMS)

REAL(KIND=JPRB), INTENT(INOUT) :: PAEROD_HAT(KDLEN,KMXCOUNT) ! AEROSOL OPT DEPTH GRADIENT 

!*       0.5   LOCAL VARIABLES
!              ---------------
!INTEGER(KIND=JPIM), PARAMETER :: IWAVLMX=7 ! Max number of MODIS channels
!INTEGER(KIND=JPIM), DIMENSION(IWAVLMX) :: IWAVL=(/6, 9, 11, 14, 17, 18, 19/) ! Index for MODIS channels
INTEGER(KIND=JPIM) :: IACTAEROP ! Number of optically active aerosol species (YGFL%NACTAERO-1, for now)
INTEGER(KIND=JPIM) :: IAER, ITYP, IBIN, ISUM, IWAVLINDEX
INTEGER(KIND=JPIM) :: JAER, JK, JL, JJ, JF, JLEN, JLEV, JTAB
INTEGER(KIND=JPIM) :: IFLAG 
INTEGER(KIND=JPIM), PARAMETER  :: JTABMX=12
INTEGER(KIND=JPIM), ALLOCATABLE :: ITYPE(:) !index to determine optically active aerosol species
INTEGER(KIND=JPIM), DIMENSION(KLEN,YDDIMV%NFLEVG) :: IRH

REAL(KIND=JPRB), DIMENSION(KLEN,YDDIMV%NFLEVG)   :: ZQSAT5, ZT5, ZPF5
REAL(KIND=JPRB), DIMENSION(KLEN,YDDIMV%NFLEVG)   :: ZT, ZPF

REAL(KIND=JPRB), ALLOCATABLE   :: ZAERTAU5(:,:)
REAL(KIND=JPRB), ALLOCATABLE   :: ZAERTAU(:,:)

REAL(KIND=JPRB), ALLOCATABLE   :: ZAER5(:,:,:) ! single-species aer mixing ratios from traj (interpolated to obs locations)
REAL(KIND=JPRB), ALLOCATABLE   :: ZAER(:,:,:) ! single-species pert aer mixing ratios from traj (interpolated to obs locations)
REAL(KIND=JPRB), DIMENSION(KLEN,YDDIMV%NFLEVG) :: ZAERFT5 ! sum of single contributions of fine aer mixing ratio
REAL(KIND=JPRB), DIMENSION(KLEN,YDDIMV%NFLEVG) :: ZAERCT5 ! sum of single contributions of coarse aer mixing ratio
REAL(KIND=JPRB), DIMENSION(KLEN,YDDIMV%NFLEVG) :: ZAERSMMR5 ! fine aer mixing ratios from traj
REAL(KIND=JPRB), DIMENSION(KLEN,YDDIMV%NFLEVG) :: ZAERSMMR ! fine aer mixing ratios pert
REAL(KIND=JPRB), DIMENSION(KLEN,YDDIMV%NFLEVG) :: ZAERLGMR5 ! coarse aer mixing ratios from traj
REAL(KIND=JPRB), DIMENSION(KLEN,YDDIMV%NFLEVG) :: ZAERLGMR !  coarse aer mixing ratios pert


REAL(KIND=JPRB), ALLOCATABLE :: ZFRAERSM5(:,:,:) ! fraction of mixing ratios wrt fine mass
REAL(KIND=JPRB), ALLOCATABLE :: ZFRAERLG5(:,:,:) ! fraction of mixing ratios wrt fine mass

INTEGER(KIND=JPIM), PARAMETER:: JPACTAERSM=7, JPACTAERLG=4
INTEGER(KIND=JPIM), ALLOCATABLE :: IACTAERSM(:), IACTAERLG(:)

REAL(KIND=JPRB), DIMENSION(KDLEN,KMXCOUNT) :: ZAEROD5 ! aer optical depth
REAL(KIND=JPRB), ALLOCATABLE :: ZALF5(:)
REAL(KIND=JPRB)   :: ZRHCL5, ZAEREXT5
REAL(KIND=JPRB), DIMENSION(KLEN,YDDIMV%NFLEVG):: ZDP5 ! pressure difference from trajectory
REAL(KIND=JPRB)   :: ZAEREXT, ZDP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "satur.intfb.h"
#include "abor1.intfb.h"
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AOD_DUALCV_AD',0,ZHOOK_HANDLE)
ASSOCIATE(NACTAERO=>YGFL%NACTAERO, NAERO=>YGFL%NAERO, NGEMS=>YGFL%NGEMS, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & RRHTAB=>YREAERSNK%RRHTAB, &
 & NBIN=>YREAERSRC%NBIN, NMAXTAER=>YREAERSRC%NMAXTAER, NTYP=>YREAERSRC%NTYP, &
 & NTYPAER=>YREAERSRC%NTYPAER)

! Check that total number of aerosol bins is not larger than NACTAERO
ISUM=0
DO IAER=1,NMAXTAER
  ISUM=ISUM+NTYPAER(IAER)
ENDDO
IF (ISUM > NACTAERO) THEN
  CALL ABOR1('AOD_DUALCV_AD:TOTAL NUMBER OF REQUESTED BINS PER TYPE EXCEEDS NACTAERO')
ENDIF


IACTAEROP=NACTAERO-1 ! Number of optically active aerosol species

! Check that sum of active fine mode and coarse mode does not exceed total number of
! optically active species

 IF(( JPACTAERSM + JPACTAERLG) > IACTAEROP)  THEN
  CALL ABOR1('AOD_TL:SUM OF FINE AND COARSE EXCEEDS IACTAEROP')
 ENDIF


ALLOCATE(ZAER5(KLEN,NFLEVG,IACTAEROP))
ALLOCATE(ZAER(KLEN,NFLEVG,IACTAEROP))
ALLOCATE(ITYPE(IACTAEROP))
ALLOCATE(ZAERTAU(KLEN,IACTAEROP))
ALLOCATE(ZAERTAU5(KLEN,IACTAEROP))
ALLOCATE(ZFRAERSM5(KLEN,NFLEVG,IACTAEROP))
ALLOCATE(ZFRAERLG5(KLEN,NFLEVG,IACTAEROP))
ALLOCATE(ZALF5(IACTAEROP))


ZAER5(:,:,:)=0.0_JPRB
ZAER(:,:,:)=0.0_JPRB
ITYPE(:)=0

! Extract aerosol mixing ratios from GEMS profiles structure
IF(NAERO > 0) THEN
  DO JLEN=1,KLEN
    DO JF=1,NGEMS

      IF(YDGEMSPROF5(JLEN,JF)%IGRIB == 210001) THEN ! Sea-salt first bin
       IAER=1
       ITYPE(IAER)=1
       ZAER5(JLEN,:,IAER) = YDGEMSPROF5(JLEN,JF)%MODELPROF(:)
      ENDIF
      IF(YDGEMSPROF5(JLEN,JF)%IGRIB == 210002) THEN ! Sea-salt second bin
       IAER=2
       ITYPE(IAER)=1
       ZAER5(JLEN,:,IAER) = YDGEMSPROF5(JLEN,JF)%MODELPROF(:)
      ENDIF
      IF(YDGEMSPROF5(JLEN,JF)%IGRIB == 210003) THEN ! Sea-salt third bin
       IAER=3
       ITYPE(IAER)=1
       ZAER5(JLEN,:,IAER) = YDGEMSPROF5(JLEN,JF)%MODELPROF(:)
      ENDIF
      IF(YDGEMSPROF5(JLEN,JF)%IGRIB == 210004) THEN ! Desert dust first bin
       IAER=4
       ITYPE(IAER)=2
       ZAER5(JLEN,:,IAER) = YDGEMSPROF5(JLEN,JF)%MODELPROF(:)
      ENDIF
      IF(YDGEMSPROF5(JLEN,JF)%IGRIB == 210005) THEN ! Desert dust second bin
       IAER=5
       ITYPE(IAER)=2
       ZAER5(JLEN,:,IAER) = YDGEMSPROF5(JLEN,JF)%MODELPROF(:)
      ENDIF
      IF(YDGEMSPROF5(JLEN,JF)%IGRIB == 210006) THEN ! Desert dust third bin
       IAER=6
       ITYPE(IAER)=2
       ZAER5(JLEN,:,IAER) = YDGEMSPROF5(JLEN,JF)%MODELPROF(:)
      ENDIF
      IF(YDGEMSPROF5(JLEN,JF)%IGRIB == 210007) THEN ! Organic matter hydrophobic
       IAER=7
       ITYPE(IAER)=3
       ZAER5(JLEN,:,IAER) = YDGEMSPROF5(JLEN,JF)%MODELPROF(:)
      ENDIF
      IF(YDGEMSPROF5(JLEN,JF)%IGRIB == 210008) THEN ! Organic matter hydrophilic
       IAER=8
       ITYPE(IAER)=3
       ZAER5(JLEN,:,IAER) = YDGEMSPROF5(JLEN,JF)%MODELPROF(:)
      ENDIF
      IF(YDGEMSPROF5(JLEN,JF)%IGRIB == 210009) THEN ! Black carbon hydrophobic
       IAER=9
       ITYPE(IAER)=4
       ZAER5(JLEN,:,IAER) = YDGEMSPROF5(JLEN,JF)%MODELPROF(:)
      ENDIF
      IF(YDGEMSPROF5(JLEN,JF)%IGRIB == 210010) THEN ! Black carbon hydrophilic
       IAER=10
       ITYPE(IAER)=4
       ZAER5(JLEN,:,IAER) = YDGEMSPROF5(JLEN,JF)%MODELPROF(:)
      ENDIF
      IF(YDGEMSPROF5(JLEN,JF)%IGRIB == 210011) THEN ! Sulphate  (SO4)
       IAER=11
       ITYPE(IAER)=5
       ZAER5(JLEN,:,IAER) = YDGEMSPROF5(JLEN,JF)%MODELPROF(:)
      ENDIF
      IF(YDGEMSPROF5(JLEN,JF)%IGRIB == 210048) THEN ! Coarse aerosol mixing ratio and pert
        ZAERLGMR5(JLEN,:)=YDGEMSPROF5(JLEN,JF)%MODELPROF(:)
        ZAERLGMR(JLEN,:)=YDGEMSPROF(JLEN,JF)%MODELPROF(:)
      ENDIF
      IF(YDGEMSPROF5(JLEN,JF)%IGRIB == 210047) THEN ! Fine aerosol mixing ratio and pert
        ZAERSMMR5(JLEN,:)=YDGEMSPROF5(JLEN,JF)%MODELPROF(:)
        ZAERSMMR(JLEN,:)=YDGEMSPROF(JLEN,JF)%MODELPROF(:)
      ENDIF

    ENDDO ! loop over GEMS species
 ENDDO
ENDIF

! Compute fine mode mixing ratio by summing single contributions
    ZAERFT5(:,:) = 0.0_JPRB
    ZAERFT5(:,:) = ZAER5(:,:,1)+ ZAER5(:,:,4)  + ZAER5(:,:,7) +ZAER5(:,:,8)+ &
    &              ZAER5(:,:,9)+ ZAER5(:,:,10) + ZAER5(:,:,11)

! Compute coarse mode mixing ratio by summing single contributions
    ZAERCT5(:,:) = 0.0_JPRB
    ZAERCT5(:,:) = ZAER5(:,:,2)+ ZAER5(:,:,3)  + ZAER5(:,:,5) +ZAER5(:,:,6)


! BEN the perturbations on the various species are computed from the perturbation
! on the total mass mixing ratio using the mass fraction assumed constant

ZFRAERSM5(:,:,:) = 0.0_JPRB
ZFRAERLG5(:,:,:) = 0.0_JPRB

ALLOCATE(IACTAERSM(JPACTAERSM))
ALLOCATE(IACTAERLG(JPACTAERLG))

IACTAERSM(1)=1
IACTAERSM(2)=4
IACTAERSM(3)=7
IACTAERSM(4)=8
IACTAERSM(5)=9
IACTAERSM(6)=10
IACTAERSM(7)=11

IACTAERLG(1)=2
IACTAERLG(2)=3
IACTAERLG(3)=5
IACTAERLG(4)=6

DO JLEN=1,KLEN
  DO JLEV=1,NFLEVG

! Fine mode
    DO JAER=1,JPACTAERSM
      IF(ZAERFT5(JLEN,JLEV) /= 0.0_JPRB) THEN
        ZFRAERSM5(JLEN,JLEV,IACTAERSM(JAER)) = ZAER5(JLEN,JLEV,IACTAERSM(JAER))/ZAERFT5(JLEN,JLEV)
      ENDIF
    ENDDO
! Coarse mode
    DO JAER=1,JPACTAERLG
      IF(ZAERCT5(JLEN,JLEV) /= 0.0_JPRB) THEN
        ZFRAERLG5(JLEN,JLEV,IACTAERLG(JAER)) = ZAER5(JLEN,JLEV,IACTAERLG(JAER))/ZAERCT5(JLEN,JLEV)
      ENDIF
    ENDDO

  ENDDO
ENDDO


!! Compute fraction of given species (and bin) wrt total mass mixing ratio

!DO JLEN=1,KLEN
!  DO JAER=1,IACTAEROP
!    DO JLEV=1,NFLEVG
!      IF(ZAERTMR5(JLEN,JLEV) /= 0.0_JPRB) THEN
!        ZFRACAER5(JLEN,JLEV,JAER) = ZAER5(JLEN,JLEV,JAER)/ZAERTMR5(JLEN,JLEV)
!      ELSE
!        ZFRACAER5(JLEN,JLEV,JAER) = 0.0_JPRB
!      ENDIF
!    ENDDO
!  ENDDO
!ENDDO

! Compute relative humidity at observation points, on model levels
ZT5(1:KLEN,:) = PTF5(1:KLEN,1:NFLEVG) ! trajectory
ZPF5(1:KLEN,:)= PPRESF5(1:KLEN,:)     ! trajectory
ZT(1:KLEN,:) = 0.0_JPRB       ! perturb
ZPF(1:KLEN,:)= 0.0_JPRB       ! perturb
!CALL SATURAD (1 , KLEN , KLEN  , 1 , NFLEVG,&
!  & ZPF5, ZT5 , ZQSAT5, &
!  & ZPF,  ZT ,  ZQSAT)

IFLAG=2
CALL SATUR (1 , KLEN , KLEN  , 1 , NFLEVG,&
  & ZPF5, ZT5 , ZQSAT5 , IFLAG)


!PPRESF(1:KLEN,:)=PPRESF(1:KLEN,:)+ZPF(1:KLEN,:)     ! perturb in pressure - do not include
!PTF(1:KLEN,:)= PTF(1:KLEN,:) + ZT(1:KLEN,:)         ! perturb in temperature - do not include 
!ZT(1:KLEN,:) = 0.0_JPRB       
!ZPF(1:KLEN,:)= 0.0_JPRB   

!-- define RH index from "clear-sky" relative humidity
IRH(:,:)=1
DO JK=1,NFLEVG
  DO JL=1,KLEN
    ZRHCL5=(PQF5(JL,JK)/ZQSAT5(JL,JK))*100._JPRB
    DO JTAB=1,JTABMX
      IF (ZRHCL5 > RRHTAB(JTAB)) THEN
        IRH(JL,JK)=JTAB
      ENDIF
    ENDDO
! Save the pressure difference from trajectory 
    ZDP5(JL,JK)=PPRESH5(JL,JK)-PPRESH5(JL,JK-1)
  ENDDO
ENDDO

    IF(KMXCOUNT ==1) IWAVLINDEX=9   ! 550nm

 ZAEROD5(:,:)=0.0_JPRB
! Trajectory computations
 DO JJ=1,KMXCOUNT

!   IWAVLINDEX is the wavelength index: for now the choice of channels is tailored to MODIS optical
!         depth retrievals (Remer et al. 2005 and Benedetti et al, 2009, ECMWF Tech. Memo 571).
!
!      IWAVLINDEX=IWAVL(JJ)

  DO JL=1,KLEN
   DO JAER=1,IACTAEROP

      ZAERTAU5(JL,JAER)= 0.0_JPRB

      ITYP=NTYP(JAER)
      IBIN=NBIN(JAER)
      IF(ITYP /= 0 .AND. IBIN == 0) THEN
       WRITE(NULERR,*) 'AT LEAST ONE BIN NEEDS TO BE ALLOCATED FOR TYPE ', ITYP,'!'
       WRITE(NULERR,*) 'PROGRAM WILL STOP'
       CALL ABOR1('') 
      ENDIF
     IF(ITYP /= ITYPE(JAER)) THEN
      WRITE(NULERR,*)'AOD_DUALCV_AD: AEROSOL TYPE IS NOT MATCHING', ITYP
      WRITE(NULERR,*) 'PROGRAM WILL STOP'
      CALL ABOR1('')
     ENDIF


      DO JK=1,NFLEVG
      
         IF (ITYP == 1) THEN
          ZALF5(JAER)=ALF_SS(IRH(JL,JK),IWAVLINDEX,IBIN)
         ELSEIF (ITYP == 2) THEN
          ZALF5(JAER)=ALF_DD(IBIN,IWAVLINDEX)
         ELSEIF (ITYP == 3) THEN
          ZALF5(JAER)=ALF_OM(IRH(JL,JK),IWAVLINDEX)
         ELSEIF (ITYP == 4 .OR. ITYP == 6) THEN
          ZALF5(JAER)=ALF_BC(IWAVLINDEX)
         ELSEIF (ITYP == 5 .OR. ITYP == 7 .OR. ITYP == 8 .OR. ITYP == 9) THEN
          ZALF5(JAER)=ALF_SU(IRH(JL,JK),IWAVLINDEX)
         ENDIF

! convert units from m^2/g to m^2/kg
         ZALF5(JAER)=ZALF5(JAER)*1000._JPRB

         ZAEREXT5=ZAER5(JL,JK,JAER)*ZALF5(JAER)
         ZAERTAU5(JL,JAER)  =ZAERTAU5(JL,JAER)+ZAEREXT5 * (ZDP5(JL,JK)/RG)
 
     ENDDO  ! loop over vertical levels
      ZAEROD5(JL,JJ)=ZAEROD5(JL,JJ)+ZAERTAU5(JL,JAER)
    ENDDO ! loop over aerosol type
   ENDDO ! loop over horizontal observational points
 ENDDO ! loop over MODIS channels


! Security check for negative optical depths (adjoint)
   DO  JJ = 1,KMXCOUNT
    DO JL=1, KLEN
     IF(ZAEROD5(JL,JJ) < 0.0_JPRB) THEN
      PAEROD_HAT(JL,JJ)= 0.0_JPRB
     ENDIF
    ENDDO
   ENDDO

!---------------------------------------------------------
! Adjoint calculations
!---------------------------------------------------------
DO JJ=1,KMXCOUNT

!   IWAVLINDEX is the wavelength index: for now the choice of channels is tailored to MODIS optical
!         depth retrievals (Remer et al. 2005 and Benedetti et al, 2009, ECMWF Tech. Memo 571)
!
!      IWAVLINDEX=IWAVL(JJ)

  DO JL=1,KLEN
    DO JAER=IACTAEROP,1,-1

! Initialize local variables
      ZDP     = 0.0_JPRB
      ZAEREXT = 0.0_JPRB
      ZAERTAU(JL,JAER)=0.0_JPRB

      ZAERTAU(JL,JAER)= ZAERTAU(JL,JAER)+ PAEROD_HAT(JL,JJ)

!-- ITYP is the aerosol type 1:SeaSalt,   2:DesertDust,   3:OrganicMatter, 4: BlackCarbon,
!                            7:Strat background
!   IBIN is the bin index: 1-3:SS, 1-3:DD, 1-2:OM, 1-2:BC, 1:STRAT BACKGROUND

      ITYP=NTYP(JAER)
      IBIN=NBIN(JAER)
      IF(ITYP /= 0 .AND. IBIN == 0) THEN
        WRITE(NULERR,*) 'AT LEAST ONE BIN NEEDS TO BE ALLOCATED FOR TYPE ', ITYP,'!'
        WRITE(NULERR,*) 'PROGRAM WILL STOP'
        CALL ABOR1('') 
      ENDIF
      IF(ITYP /= ITYPE(JAER)) THEN
       WRITE(NULERR,*)'AOD_DUALCV_AD: AEROSOL TYPE IS NOT MATCHING', ITYP
       WRITE(NULERR,*) 'PROGRAM WILL STOP'
       CALL ABOR1('')
      ENDIF

      DO JK=NFLEVG,1,-1
      
         IF (ITYP == 1) THEN
          ZALF5(JAER)=ALF_SS(IRH(JL,JK),IWAVLINDEX,IBIN)
         ELSEIF (ITYP == 2) THEN
          ZALF5(JAER)=ALF_DD(IBIN,IWAVLINDEX)
         ELSEIF (ITYP == 3) THEN
          ZALF5(JAER)=ALF_OM(IRH(JL,JK),IWAVLINDEX)
         ELSEIF (ITYP == 4 .OR. ITYP == 6) THEN
          ZALF5(JAER)=ALF_BC(IWAVLINDEX)
         ELSEIF (ITYP == 5 .OR. ITYP == 7 .OR. ITYP == 8 .OR. ITYP == 9) THEN
          ZALF5(JAER)=ALF_SU(IRH(JL,JK),IWAVLINDEX)
         ENDIF

! convert units from m^2/g to m^2/kg
            ZALF5(JAER)=ZALF5(JAER)*1000._JPRB

            ZAEREXT5=ZAER5(JL,JK,JAER)*ZALF5(JAER)
 
            ZAEREXT= ZAEREXT + (ZDP5(JL,JK)/RG)* ZAERTAU(JL,JAER)
            ZDP    = ZDP + ZAEREXT5/RG * ZAERTAU (JL,JAER)  
! For now set ZDP to zero here and avoid increments in surface pressure
!         ZDP= 0.0_JPRB
   
            ZAER(JL,JK,JAER) = ZAER(JL,JK,JAER) + ZALF5(JAER)* ZAEREXT
            ZAEREXT= 0.0_JPRB

            PPRESH(JL,JK)   = PPRESH(JL,JK)  + ZDP
            PPRESH(JL,JK-1) = PPRESH(JL,JK-1)- ZDP
            ZDP =0.0_JPRB
  
      ENDDO  ! loop over vertical levels
      ZAERTAU(JL,JAER)=0.0_JPRB 
    ENDDO
    PAEROD_HAT(JL,JJ)=0.0_JPRB
  ENDDO
ENDDO

!! BEN the gradient of the total mass mixing ratio are computed from the gradient of
!  the various species using the mass fraction assumed constant 

ZAERLGMR(:,:)=0.0_JPRB
DO JLEN=1,KLEN
  DO JAER=JPACTAERLG,1,-1
    ZAERLGMR(JLEN,:) = ZAERLGMR(JLEN,:) + ZAER(JLEN,:,IACTAERLG(JAER))* ZFRAERLG5(JLEN,:,IACTAERLG(JAER))
    ZAER(JLEN,:,IACTAERLG(JAER))=0.0_JPRB
  ENDDO
ENDDO
ZAERSMMR(:,:)=0.0_JPRB
DO JLEN=1,KLEN
  DO JAER=JPACTAERSM,1,-1
    ZAERSMMR(JLEN,:) = ZAERSMMR(JLEN,:) + ZAER(JLEN,:,IACTAERSM(JAER))* ZFRAERSM5(JLEN,:,IACTAERSM(JAER))
    ZAER(JLEN,:,IACTAERSM(JAER))=0.0_JPRB
  ENDDO
ENDDO

! Put back gradient of cost function with respect to total aerosol mixing ratio
IF(NAERO > 0) THEN
  DO JLEN=1,KLEN
    DO JF=1,NGEMS
      IF(YDGEMSPROF5(JLEN,JF)%IGRIB == 210047) THEN 
        YDGEMSPROF(JLEN,JF)%MODELPROF(:) = YDGEMSPROF(JLEN,JF)%MODELPROF(:) + ZAERSMMR(JLEN,:)
        ZAERSMMR(JLEN,:)=0.0_JPRB
      ENDIF
      IF(YDGEMSPROF5(JLEN,JF)%IGRIB == 210048) THEN
        YDGEMSPROF(JLEN,JF)%MODELPROF(:) = YDGEMSPROF(JLEN,JF)%MODELPROF(:) + ZAERLGMR(JLEN,:)
        ZAERLGMR(JLEN,:)=0.0_JPRB
      ENDIF
    ENDDO
  ENDDO
ENDIF

DEALLOCATE(ZAER5)
DEALLOCATE(ZAER)
DEALLOCATE(ITYPE)
DEALLOCATE(ZAERTAU)
DEALLOCATE(ZAERTAU5)
DEALLOCATE(ZFRAERSM5)
DEALLOCATE(ZFRAERLG5)
DEALLOCATE(ZALF5)
!-----------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('AOD_DUALCV_AD',1,ZHOOK_HANDLE)
END SUBROUTINE AOD_DUALCV_AD
