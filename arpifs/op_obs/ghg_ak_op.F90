SUBROUTINE GHG_AK_OP(YDDIMV,KDLEN,KLEN,KDCOUNT,CDPAR,KCOUNT,&
 & KAK,PWAK,PAPAK,PRESO,PRESH5,PRESF5,YDGEMSPROF5,&
 & KDPP,PXGEMS,PDIFSP)  

!**** GHG_AK_OP - Observation operator for GHG based on GRG_AK_OP

!     S. Massart              ECMWF           22-Feb-15

!     PURPOSE
!     -------

!        COMPUTE THE COLUMN-AVERAGED DRY-AIR MOLE FRACTIONS OF GHG TRACE GASES.

!**   INTERFACE
!     ---------

!        CALL GHG_AK_OP(KDLEN,KLEN,KDCOUNT,CDPAR,KCOUNT,
!    I                  KAK,PWAK,PRESO,PRESH5,PRESF5,YDGEMSPROF5,
!    O                  KDPP,PXGEMS)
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
!           PRESH5  : HALF LEVEL PRESSURES                      (INPUT)
!           PRESF5  : FULL LEVEL PRESSURES                      (INPUT)
!           YDGEMSPROF5: GHG AT MODEL FULL LEVELS                (INPUT)
!           KDPP    : Number of fields, dimension of PXPP
!           PXGEMS   : GHG layer value                           (OUTPUT)

!        GHG_AK_OP IS CALLED FROM HOP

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
!     -------------

!     ------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE PARCMA   , ONLY : JPMX_AK
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULERR
USE YOMDIMF  , ONLY : YRDIMF
USE YOMCST   , ONLY : RG, RMD, RMCH4, RMCO2
USE YOM_YGFL , ONLY : YGFL
USE TYPE_GEMS_PROFILES, ONLY : TYPE_GEMSPROF

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDCOUNT
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDPAR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCOUNT(KDLEN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KAK(KDLEN,KDCOUNT)  
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWAK(KDLEN,KDCOUNT,JPMX_AK) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPAK(KDLEN,KDCOUNT,JPMX_AK)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESO(KDLEN,KDCOUNT,JPMX_AK) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESH5(KDLEN,0:YDDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESF5(KDLEN,YDDIMV%NFLEVG) 
TYPE (TYPE_GEMSPROF),INTENT(IN)  :: YDGEMSPROF5(KDLEN,YGFL%NGEMS)
INTEGER(KIND=JPIM),INTENT(IN)    :: KDPP
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXGEMS(KDLEN,KDCOUNT,KDPP) 
REAL(KIND=JPRB)   ,INTENT(INOUT), OPTIONAL :: PDIFSP(KDLEN,KDCOUNT) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB), ALLOCATABLE :: ZGEMS_Q5(:)

INTEGER(KIND=JPIM)            :: JGEMS,JGHG,JLEN
INTEGER(KIND=JPIM)            :: IMXCNT,INPP,IAK
INTEGER(KIND=JPIM)            :: JLEVP
LOGICAL, DIMENSION(YGFL%NGHG) :: LLGHG
REAL(KIND=JPRB)               :: ZRGI, ZMMR2VMR
REAL(KIND=JPRB)               :: ZHOOK_HANDLE

REAL(KIND=JPRB), ALLOCATABLE :: ZDP(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZWEIGHT(:) 
REAL(KIND=JPRB), ALLOCATABLE :: ZWAK_MOD(:,:) 
REAL(KIND=JPRB), ALLOCATABLE :: ZAPAK_MOD(:,:) 
REAL(KIND=JPRB), ALLOCATABLE :: ZGEMSMODELH5(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGEMSMODELF5(:)

INTEGER(KIND=JPIM)            :: IMXKAK
REAL(KIND=JPRB)               :: PMXPAK, SLOPE, OFFSET
CHARACTER(LEN=1), PARAMETER   :: LLVINT='L' 
! 'C' for constant vertical interpolation
! 'L' for logarithmic vertical interpolation

!     ------------------------------------------------------------------
ASSOCIATE(NPPM=>YRDIMF%NPPM, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NGHG=>YGFL%NGHG, YGHG=>YGFL%YGHG, NGEMS=>YGFL%NGEMS)
IF (LHOOK) CALL DR_HOOK('GHG_AK_OP',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------


!*    1.  PREPARATION

IF (CDPAR == 'CO2') THEN 
  ZMMR2VMR=RMD/RMCO2
ELSEIF (CDPAR == 'CH4') THEN 
  ZMMR2VMR=RMD/RMCH4
ELSE   
  WRITE(NULERR,*) 'GHG_AK_OP: ROUTINE DOES NOT RECONIZE PARAMETER =',CDPAR
  CALL ABOR1('GHG_AK_OP: ROUTINE DOES NOT RECONIZE THE INPUT PARAMETER')
ENDIF 
ZRGI=1.0_JPRB/RG
INPP=0

!*    1.1 MAX. NO. OF LEVELS/obs

IMXCNT = MAXVAL(KCOUNT(1:KLEN))
IF(IMXCNT > 1) THEN
  WRITE(NULERR,*) 'GHG_AK_OP: ROUTINE DOES NOT WORK FOR IMXCNT>1. IMXCNT=',IMXCNT
  CALL ABOR1('GHG_AK_OP: ROUTINE DOES NOT WORK FOR IMXCNT>1.')
ENDIF

!*    1.2 GHG VARIABLE 

DO JGHG=1,NGHG
  LLGHG(JGHG)=CDPAR == TRIM(YGHG(JGHG)%CNAME)
ENDDO

!*    1.3 INTERPOLATION OF PWAK AND PAPAK ON MODEL LEVELS

ALLOCATE(ZWAK_MOD(KDLEN,NFLEVG))
ALLOCATE(ZAPAK_MOD(KDLEN,NFLEVG))
ZWAK_MOD(:,:)=0.0_JPRB
ZAPAK_MOD(:,:)=0.0_JPRB

DO JLEN=1,KLEN
  IMXKAK = KAK(JLEN,1)
  PMXPAK = PRESO(JLEN,1,IMXKAK)
  IF (IMXKAK > 0 ) THEN 
    IAK = 1 
    ! Constant value between the levels
    IF (LLVINT=='C' ) THEN 
      DO JLEVP=1, NFLEVG
        IF (PRESF5(JLEN,JLEVP) > PRESO(JLEN,1,IAK)) IAK = IAK + 1
        IF (IAK > KAK(JLEN,1)) IAK = KAK(JLEN,1)
        ZWAK_MOD(JLEN,JLEVP) = PWAK(JLEN,1,IAK)
        ZAPAK_MOD(JLEN,JLEVP) = PAPAK(JLEN,1,IAK)
      ENDDO
    ! logarithmic interpolation
    ELSEIF (LLVINT=='L' ) THEN 
      DO JLEVP=1, NFLEVG
        IF (PRESF5(JLEN,JLEVP) > PRESO(JLEN,1,IAK)) IAK = IAK + 1
        IF (IAK > IMXKAK) IAK = IMXKAK
        IF (IAK == 1 ) THEN 
          ZWAK_MOD(JLEN,JLEVP) = PWAK(JLEN,1,IAK)
          ZAPAK_MOD(JLEN,JLEVP) = PAPAK(JLEN,1,IAK)
        ELSEIF (PRESF5(JLEN,JLEVP) > PMXPAK) THEN 
          ZWAK_MOD(JLEN,JLEVP) = PWAK(JLEN,1,IMXKAK)
          ZAPAK_MOD(JLEN,JLEVP) = PAPAK(JLEN,1,IMXKAK)
        ELSE
        	SLOPE = (PWAK(JLEN,1,IAK) - PWAK(JLEN,1,IAK-1)) &
	        & / (LOG(PRESO(JLEN,1,IAK)) - LOG(PRESO(JLEN,1,IAK-1)))
          OFFSET = PWAK(JLEN,1,IAK) - SLOPE * LOG(PRESO(JLEN,1,IAK))
          ZWAK_MOD(JLEN,JLEVP) = SLOPE * LOG(PRESF5(JLEN,JLEVP)) + OFFSET
        	!
      	  SLOPE = (PAPAK(JLEN,1,IAK) - PAPAK(JLEN,1,IAK-1)) &
  	      & / (LOG(PRESO(JLEN,1,IAK)) - LOG(PRESO(JLEN,1,IAK-1)))
	        OFFSET = PAPAK(JLEN,1,IAK) - SLOPE * LOG(PRESO(JLEN,1,IAK))
          ZAPAK_MOD(JLEN,JLEVP) = SLOPE * LOG(PRESF5(JLEN,JLEVP)) + OFFSET
        ENDIF	
      ENDDO
    ENDIF
  ENDIF
ENDDO

!*    1.4 COMPUTE DIFFERENCE OF SURFACE PRESSURE

IF (PRESENT(PDIFSP)) THEN 
  DO JLEN=1,KLEN
    PDIFSP(JLEN,1) = PDIFSP(JLEN,1) - PRESH5(JLEN,NFLEVG)
  ENDDO
ENDIF


!*    2. GHG variables:
!        Interpolate model values to averaging kernel  pressures 
!        and calculate model equivalent of obs as SUM(pgrg*wak)



PXGEMS(:,:,:) = 0.0_JPRB 
JGHG=0
DO JGEMS=1,NGEMS
  IF(YDGEMSPROF5(1,JGEMS)%CSPECIES=='GHG') THEN
    JGHG=JGHG+1
    IF(LLGHG(JGHG)) THEN
      IF(INPP+1 > KDPP) CALL ABOR1('GHG_AK_OP: KDPP EXCEEDED, GHG')
      INPP=INPP+1

!*    2.0. Safety check

      DO JLEN=1,KLEN
        IF ( MAXVAL(PAPAK(JLEN,1,1:KAK(JLEN,1))) == 0.0_JPRB ) THEN 
          WRITE(NULERR,*) 'GHG_AK_OP: STOP BECAUSE NO PRIOR INFORMATION'
          CALL ABOR1('GHG_AK_OP: STOP BECAUSE NO PRIOR INFORMATION')
        ENDIF
      ENDDO

!*    2.1. Preparation (memory allocation)      

      ALLOCATE(ZGEMSMODELF5(NFLEVG))
      ALLOCATE(ZGEMS_Q5(NFLEVG))
      ALLOCATE(ZWEIGHT(0:NFLEVG))
      ALLOCATE(ZDP(0:NFLEVG))     
      ALLOCATE(ZGEMSMODELH5(0:NFLEVG))


!*    2.3. Preparation (compute the layer weight)      

       
      DO JLEN=1,KLEN    

        IF (KAK(JLEN,1) > 0 ) THEN 

          ! Preparation (extraction of the data)     
 
          ZGEMSMODELF5(1:NFLEVG)= &
           & YDGEMSPROF5(JLEN,JGEMS)%MODELPROF(1:NFLEVG)*ZMMR2VMR
          ZGEMS_Q5(1:NFLEVG)= &
           & YDGEMSPROF5(JLEN,JGEMS)%QPROF(1:NFLEVG) 

          ! Delta P 

          ZDP(1:NFLEVG-1) = PRESF5(JLEN,2:NFLEVG) - PRESF5(JLEN,1:NFLEVG-1) 
          ZDP(0) = PRESF5(JLEN,1)
          ZDP(NFLEVG) = PRESH5(JLEN,NFLEVG) - PRESF5(JLEN,NFLEVG)

          ! 1-Q at half levels (average weight)

          ZWEIGHT(1:NFLEVG) = 1.0_JPRB - ZGEMS_Q5(1:NFLEVG) 
          ZWEIGHT(1:NFLEVG-1) = 0.5_JPRB * &
            & (ZWEIGHT(1:NFLEVG-1) + ZWEIGHT(2:NFLEVG)) 
          ZWEIGHT(0) = 1.0_JPRB - 0.5_JPRB * ZGEMS_Q5(1) 
          ZWEIGHT(NFLEVG) = 1.0_JPRB - ZGEMS_Q5(NFLEVG) 

          ! Multiplication by delta P and normalisation (weight)

          ZWEIGHT(0:NFLEVG) = ZWEIGHT(0:NFLEVG) * ZDP(0:NFLEVG)
          ZWEIGHT(0:NFLEVG) = ZWEIGHT(0:NFLEVG) / SUM(ZWEIGHT(0:NFLEVG))

          ! Intergration of the a priori profile 

          ZGEMSMODELH5(1:NFLEVG-1) = &
            & 0.5_JPRB * (ZAPAK_MOD(JLEN,1:NFLEVG-1) &
            &		+ ZAPAK_MOD(JLEN,2:NFLEVG))
          ZGEMSMODELH5(0) = 0.5_JPRB * ZAPAK_MOD(JLEN,1)
          ZGEMSMODELH5(NFLEVG) = ZAPAK_MOD(JLEN,NFLEVG)

          PXGEMS(JLEN,1,INPP) = &
            & SUM(ZGEMSMODELH5(0:NFLEVG)*ZWEIGHT(0:NFLEVG))

          ! Intergration of the weighted model profile 

          ZGEMSMODELH5(1:NFLEVG-1) = &
            & 0.5_JPRB * (ZGEMSMODELF5(1:NFLEVG-1) *  ZWAK_MOD(JLEN,1:NFLEVG-1) &
            &		+ ZGEMSMODELF5(2:NFLEVG) *  ZWAK_MOD(JLEN,2:NFLEVG))
          ZGEMSMODELH5(0) = 0.5_JPRB * ZGEMSMODELF5(1) *  ZWAK_MOD(JLEN,1)
          ZGEMSMODELH5(NFLEVG) = ZGEMSMODELF5(NFLEVG) *  ZWAK_MOD(JLEN,NFLEVG)

          PXGEMS(JLEN,1,INPP) = PXGEMS(JLEN,1,INPP) &
            & + SUM(ZGEMSMODELH5(0:NFLEVG)*ZWEIGHT(0:NFLEVG))

          ! Intergration of the weighted a priori profile 

          ZGEMSMODELH5(1:NFLEVG-1) = &
            & 0.5_JPRB * (ZAPAK_MOD(JLEN,1:NFLEVG-1) *  ZWAK_MOD(JLEN,1:NFLEVG-1) &
            &		+ ZAPAK_MOD(JLEN,2:NFLEVG) *  ZWAK_MOD(JLEN,2:NFLEVG))
          ZGEMSMODELH5(0) = 0.5_JPRB * ZAPAK_MOD(JLEN,1) *  ZWAK_MOD(JLEN,1)
          ZGEMSMODELH5(NFLEVG) = ZAPAK_MOD(JLEN,NFLEVG) *  ZWAK_MOD(JLEN,NFLEVG)

          PXGEMS(JLEN,1,INPP) = PXGEMS(JLEN,1,INPP) &
            & - SUM(ZGEMSMODELH5(0:NFLEVG)*ZWEIGHT(0:NFLEVG))

        ENDIF
	
      ENDDO

!*    2.5. Free memory

      DEALLOCATE(ZDP)      
      DEALLOCATE(ZGEMS_Q5)
      DEALLOCATE(ZGEMSMODELH5)
      DEALLOCATE(ZGEMSMODELF5)
      DEALLOCATE(ZWEIGHT)

    ENDIF
  ENDIF
ENDDO

!*    3. End

DEALLOCATE(ZWAK_MOD)
DEALLOCATE(ZAPAK_MOD)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GHG_AK_OP',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE GHG_AK_OP

