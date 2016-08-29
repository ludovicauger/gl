SUBROUTINE GHG_AK_TL(KFLEVG,KDLEN,KLEN,KDCOUNT,KGRIBC,KCOUNT,&
 & KAK,PWAK,PAPAK,PRESO,YDGP_TL,&
 & KDPP,PXGEMS,&
 & PRESH5,PRESF5,YDGP5)

!**** GHG_AK_TL - Observation operator for GHG based on GRG_AK_OP
!                 Tangent linear version.

!     S. Massart              ECMWF           22-Feb-15

!     PURPOSE
!     -------

!        COMPUTE THE COLUMN-AVERAGED DRY-AIR MOLE FRACTIONS OF GHG TRACE GASES.

!**   INTERFACE
!     ---------


!     WHERE KDLEN   : FIRST DIMENSION (Observations)            (INPUT)
!           KLEN    : ACTUAL NUMBER OF OBSERVATIONS             (INPUT)
!           KDCOUNT : SECOND DIMENSION (Data/bodies per observation),
!                     =1 for total columns, > 1 for partial columns (INPUT)
!           CDPAR   : PARAMETER FOR POST-PROCESSING             (INPUT)
!           KCOUNT  : COUNTER FOR THE PARTICULAR OBS. PARAMETER (INPUT)
!           KAK     : Number of averaging kernel elements       (INPUT)
!           PWAK    : Weights for averaging kernels             (INPUT)
!           PAPAK   : Apriori values for averaging kernels      (INPUT)
!           PRESO   : Output PRESSURES (ak pressures)           (INPUT)

!           KDPP    : Number of fields, dimension of PXPP
!           PXGEMS   : GHG layer value                          (OUTPUT)
!           PRESH5  : HALF LEVEL PRESSURES                      (INPUT)
!           PRESF5  : FULL LEVEL PRESSURES                      (INPUT)

!        GHG_AK_TL IS CALLED FROM HOPTL

!**   METHOD
!     ------

!        COMPUTE THE WEIGHT FOR EACH LAYER OF THE MODEL VERTICAL GRID

!**   EXTERNALS
!     ---------

!**   AUTHOR  
!     ------
!     S.Massart    22-Feb-2015: Obs operator for GHG variables 
!                              using TCCON-like vertical integration

!**   MODIFICATIONS
!O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     A. Geer     29-Dec-2015    OOPS cleaning: remove GEMSPROF and GFL references

!     -------------

!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE PARCMA   , ONLY : JPMX_AK
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULERR
USE YOMCST   , ONLY : RG, RMD, RMCH4, RMCO2
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, IH

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEVG
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDCOUNT
INTEGER(KIND=JPIM),INTENT(IN)    :: KGRIBC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCOUNT(KDLEN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KAK(KDLEN,KDCOUNT)  
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWAK(KDLEN,KDCOUNT,JPMX_AK) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPAK(KDLEN,KDCOUNT,JPMX_AK)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESO(KDLEN,KDCOUNT,JPMX_AK) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESH5(KDLEN,0:KFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESF5(KDLEN,KFLEVG)
TYPE (TYPE_GOM_PLUS),INTENT(IN)  :: YDGP5
TYPE (TYPE_GOM_PLUS),INTENT(IN)  :: YDGP_TL
INTEGER(KIND=JPIM),INTENT(IN)    :: KDPP
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PXGEMS(KDLEN,KDCOUNT,KDPP) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB), ALLOCATABLE :: ZGEMS_Q5(:)

INTEGER(KIND=JPIM)            :: JGEMS,JLEN
INTEGER(KIND=JPIM)            :: IMXCNT,INPP,IAK
INTEGER(KIND=JPIM)            :: JLEVP

REAL(KIND=JPRB)               :: ZRGI, ZMMR2VMR
REAL(KIND=JPRB)               :: ZHOOK_HANDLE

REAL(KIND=JPRB), ALLOCATABLE :: ZDP(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZWEIGHT(:) 
REAL(KIND=JPRB), ALLOCATABLE :: ZWAK_MOD(:,:) 
REAL(KIND=JPRB), ALLOCATABLE :: ZGEMSMODELH(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGEMSMODELF(:)

INTEGER(KIND=JPIM)            :: IMXKAK
REAL(KIND=JPRB)               :: PMXPAK, SLOPE, OFFSET
CHARACTER(LEN=1), PARAMETER   :: LLVINT='L' 
! 'C' for constant vertical interpolation
! 'L' for logarithmic vertical interpolation

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GHG_AK_TL',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------



!*    0. Safety checks

DO JLEN=1,KLEN
  IF ( KAK(JLEN,1) > JPMX_AK ) THEN 
    CALL ABOR1('GHG_AK_TL: STOP BECAUSE JPMX_AK TOO LOW')
  ENDIF
ENDDO

!*    1.  PREPARATION

IF (KGRIBC==210061) THEN 
  ZMMR2VMR=RMD/RMCO2
ELSEIF (KGRIBC==210062) THEN 
  ZMMR2VMR=RMD/RMCH4
ELSE   
  WRITE(NULERR,*) 'GHG_AK_TL: ROUTINE DOES NOT RECONIZE PARAMETER =',KGRIBC
  CALL ABOR1('GHG_AK_TL: ROUTINE DOES NOT RECONIZE THE INPUT PARAMETER')
ENDIF 
ZRGI=1.0_JPRB/RG
INPP=0

!*    1.1 MAX. NO. OF LEVELS/obs

IMXCNT = MAXVAL(KCOUNT(1:KLEN))
IF(IMXCNT > 1) THEN
  WRITE(NULERR,*) 'GHG_AK_TL: ROUTINE DOES NOT WORK FOR IMXCNT>1. IMXCNT=',IMXCNT
  CALL ABOR1('GHG_AK_TL: ROUTINE DOES NOT WORK FOR IMXCNT>1.')
ENDIF

!*    1.3 INTERPOLATION OF PWAK AND PAPAK ON MODEL LEVELS

ALLOCATE(ZWAK_MOD(KDLEN,KFLEVG))
ZWAK_MOD(:,:)=0.0_JPRB

DO JLEN=1,KLEN
  IMXKAK = KAK(JLEN,1)
  PMXPAK = PRESO(JLEN,1,IMXKAK)
  IF (IMXKAK > 0 ) THEN 
    IAK = 1 
    ! Constant value between the levels
    IF (LLVINT=='C' ) THEN 
      DO JLEVP=1, KFLEVG
        IF (PRESF5(JLEN,JLEVP) > PRESO(JLEN,1,IAK)) IAK = IAK + 1
        IF (IAK > KAK(JLEN,1)) IAK = KAK(JLEN,1)
        ZWAK_MOD(JLEN,JLEVP) = PWAK(JLEN,1,IAK)
      ENDDO
    ! logarithmic interpolation
    ELSEIF (LLVINT=='L' ) THEN 
      DO JLEVP=1, KFLEVG
        IF (PRESF5(JLEN,JLEVP) > PRESO(JLEN,1,IAK)) IAK = IAK + 1
        IF (IAK > IMXKAK) IAK = IMXKAK
        IF (IAK == 1 ) THEN 
          ZWAK_MOD(JLEN,JLEVP) = PWAK(JLEN,1,IAK)
        ELSEIF (PRESF5(JLEN,JLEVP) > PMXPAK) THEN 
          ZWAK_MOD(JLEN,JLEVP) = PWAK(JLEN,1,IMXKAK)
        ELSE
          SLOPE = (PWAK(JLEN,1,IAK) - PWAK(JLEN,1,IAK-1)) &
            & / (LOG(PRESO(JLEN,1,IAK)) - LOG(PRESO(JLEN,1,IAK-1)))
          OFFSET = PWAK(JLEN,1,IAK) - SLOPE * LOG(PRESO(JLEN,1,IAK))
          ZWAK_MOD(JLEN,JLEVP) = SLOPE * LOG(PRESF5(JLEN,JLEVP)) + OFFSET
        ENDIF	
      ENDDO
    ENDIF
  ENDIF
ENDDO

!*    2. GHG variables:
!        Interpolate model values to averaging kernel  pressures 
!        and calculate model equivalent of obs as SUM(pgrg*wak)


PXGEMS(:,:,:)=0.0_JPRB

DO JGEMS=1,YDGP5%NGEMS
  IF(YDGP5%GEMS_IGRIB(JGEMS)==KGRIBC) THEN

      IF(INPP+1 > KDPP) CALL ABOR1('GHG_AK_TL: KDPP EXCEEDED, GHG')
      INPP=INPP+1

!*    2.1. Preparation (memory allocation)      

      ALLOCATE(ZGEMSMODELF(KFLEVG))
      ALLOCATE(ZGEMS_Q5(KFLEVG))
      ALLOCATE(ZWEIGHT(0:KFLEVG))
      ALLOCATE(ZDP(0:KFLEVG))
      ALLOCATE(ZGEMSMODELH(0:KFLEVG))

!*    2.3. Preparation (compute the layer weight)      

      DO JLEN=1,KLEN    

        IF (KAK(JLEN,1) > 0 ) THEN 

          ! Preparation (extraction of the data)      

          ZGEMSMODELF(1:KFLEVG)= &
           & YDGP_TL%GEMS(JLEN,1:KFLEVG,IH,JGEMS)*ZMMR2VMR
          ZGEMS_Q5(1:KFLEVG)=YDGP5%QF(JLEN,1:KFLEVG,IH)

          ! Delta P 

          ZDP(1:KFLEVG-1) = PRESF5(JLEN,2:KFLEVG) - PRESF5(JLEN,1:KFLEVG-1)
          ZDP(0) = PRESF5(JLEN,1)
          ZDP(KFLEVG) = PRESH5(JLEN,KFLEVG) - PRESF5(JLEN,KFLEVG)

          ! 1-Q at half levels (average)

          ZWEIGHT(1:KFLEVG) = 1.0_JPRB - ZGEMS_Q5(1:KFLEVG)
          ZWEIGHT(1:KFLEVG-1) = 0.5_JPRB * &
            & (ZWEIGHT(1:KFLEVG-1) + ZWEIGHT(2:KFLEVG))
          ZWEIGHT(0) = 1.0_JPRB - 0.5_JPRB * ZGEMS_Q5(1) 
          ZWEIGHT(KFLEVG) = 1.0_JPRB - ZGEMS_Q5(KFLEVG)

          ! Multiplication by delta P and normalisation

          ZWEIGHT(0:KFLEVG) = ZWEIGHT(0:KFLEVG) * ZDP(0:KFLEVG)
          ZWEIGHT(0:KFLEVG) = ZWEIGHT(0:KFLEVG) / SUM(ZWEIGHT(0:KFLEVG))

          ! Intergration of the weighted model profile 

          ZGEMSMODELH(1:KFLEVG-1) = &
            & 0.5_JPRB * (ZGEMSMODELF(1:KFLEVG-1) *  ZWAK_MOD(JLEN,1:KFLEVG-1) &
            &           + ZGEMSMODELF(2:KFLEVG) *  ZWAK_MOD(JLEN,2:KFLEVG))
          ZGEMSMODELH(0) = 0.5_JPRB * ZGEMSMODELF(1) *  ZWAK_MOD(JLEN,1)
          ZGEMSMODELH(KFLEVG) = ZGEMSMODELF(KFLEVG) *  ZWAK_MOD(JLEN,KFLEVG)

          PXGEMS(JLEN,1,INPP) = &
            & SUM(ZGEMSMODELH(0:KFLEVG)*ZWEIGHT(0:KFLEVG))

       ENDIF

      ENDDO

!*    2.5. Free memory

      DEALLOCATE(ZDP)      
      DEALLOCATE(ZGEMS_Q5)
      DEALLOCATE(ZGEMSMODELH)
      DEALLOCATE(ZGEMSMODELF)
      DEALLOCATE(ZWEIGHT)


  ENDIF
ENDDO

!*    3. End

DEALLOCATE(ZWAK_MOD)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GHG_AK_TL',1,ZHOOK_HANDLE)

END SUBROUTINE GHG_AK_TL

