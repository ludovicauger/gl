SUBROUTINE GHG_AK_AD(KFLEVG,KDLEN,KLEN,KDCOUNT,KGRIBC,KCOUNT,&
 & KAK,PWAK,PAPAK,PRESO,YDGP_AD,&
 & KDPP,PXGHG,&
 & PRESH5,PRESF5,YDGP5)

!**** GHG_AK_AD - Adjoint of Observation operator for GHG

!     S. Massart              ECMWF           22-Feb-15

!     PURPOSE
!     -------

!        FIND OUT A GRADIENT WITH RESPECT TO POST-PROCESSED VALUES.

!**   INTERFACE
!     ---------


!     WHERE KDLEN   : FIRST DIMENSION (Observations)            (INPUT)
!           KLEN    : ACTUAL NUMBER OF OBSERVATIONS             (INPUT)
!           KDCOUNT : SECOND DIMENSION (Data)                   (INPUT)
!           KGRIBC  : PARAMETER FOR POST-PROCESSING             (INPUT)
!           KCOUNT  : COUNTER FOR THE PARTICULAR OBS. PARAMETER (INPUT)
!           KAK     : Number of averaging kernel elements       (INPUT)
!           PWAK    : Weights for averaging kernels             (INPUT)
!           PAPAK   : Apriori values for averaging kernels      (INPUT)
!           PRESO   : Output PRESSURES (ak pressures)           (INPUT)

!           KDPP    : Number of fields                          (INPUT) 
!           PXGHG   : GHG layer value                           (INPUT)
!           PRESH5  : HALF LEVEL PRESSURES                      (INPUT)
!           PRESF5  : FULL LEVEL PRESSURES                      (INPUT)


!**   METHOD
!     ------

!        COMPUTE THE WEIGHT FOR EACH LAYER OF THE MODEL VERTICAL GRID

!**   EXTERNALS
!     ---------

!**   AUTHOR  
!     ------
!     S.Massart    22-Feb-2015: Adjoint of obs operator for GHG variables 
!                              using averaging kernels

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
INTEGER(KIND=JPIM),INTENT(IN)    :: KDPP
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXGHG(KDLEN,KDCOUNT,KDPP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESH5(KDLEN,0:KFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESF5(KDLEN,KFLEVG)
TYPE (TYPE_GOM_PLUS),INTENT(IN)  :: YDGP5
TYPE (TYPE_GOM_PLUS),INTENT(INOUT)  :: YDGP_AD

!     ------------------------------------------------------------------

REAL(KIND=JPRB), ALLOCATABLE :: ZGEMS_Q5(:)

INTEGER(KIND=JPIM)            :: JGEMS,JLEN
INTEGER(KIND=JPIM)            :: IMXCNT,INPP,IAK
INTEGER(KIND=JPIM)            :: JLEVP
LOGICAL, DIMENSION(KDLEN)     :: LLAPAK
REAL(KIND=JPRB)               :: ZRGI, ZMMR2VMR
REAL(KIND=JPRB)               :: ZHOOK_HANDLE

REAL(KIND=JPRB), ALLOCATABLE :: ZDP(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZWEIGHT(:) 
REAL(KIND=JPRB), ALLOCATABLE :: ZWAK(:) 
REAL(KIND=JPRB), ALLOCATABLE :: ZWAK_MOD(:,:) 
REAL(KIND=JPRB), ALLOCATABLE :: ZGEMSMODELH(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGEMSMODELF(:)

INTEGER(KIND=JPIM)            :: IMXKAK
REAL(KIND=JPRB)               :: ZMXPAK, ZSLOPE, ZOFFSET
CHARACTER(LEN=1), PARAMETER   :: CLVINT='L' 
! 'C' for constant vertical interpolation
! 'L' for logarithmic vertical interpolation
CHARACTER(LEN=1), PARAMETER   :: CLVER_IASI_CH4='8.3' 

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GHG_AK_AD',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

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

LLAPAK(:)=.TRUE.
ALLOCATE(ZWAK(JPMX_AK))
ALLOCATE(ZWAK_MOD(KDLEN,KFLEVG))
ZWAK(:)=0.0_JPRB
ZWAK_MOD(:,:)=0.0_JPRB

DO JLEN=1,KLEN
  IMXKAK = KAK(JLEN,1)
  ZMXPAK = PRESO(JLEN,1,IMXKAK)
  ! Check if the data have an apriori profile
  IF ( MAXVAL(PAPAK(JLEN,1,1:IMXKAK)) == 0.0_JPRB ) LLAPAK(JLEN)=.FALSE.    
  IF (CLVER_IASI_CH4 == '8.2' .AND. .NOT. LLAPAK(JLEN) .AND. KGRIBC == 210062 ) THEN
    ! IASI weights have to be transformed (only version 8.2 for CH4)
    WRITE(NULERR,*) 'GHG_AK_OP: ROUTINE IS USING VERSION 8.2 OF IASI CH4 DATA'
    CALL ABOR1('GHG_AK_OP: ROUTINE IS USING VERSION 8.2 OF IASI CH4 DATA')
    !
    ALLOCATE(ZDP(0:IMXKAK+1))     
    ZDP(0) = 5._JPRB 
    ZDP(IMXKAK+1) = 101325._JPRB 
    DO IAK=1, IMXKAK
      ZDP(IAK) = 2 * (PRESO(JLEN,1,IAK) - ZDP(IAK-1)) 
      IF (PRESO(JLEN,1,IAK) > 1000_JPRB) THEN 
        ZWAK(IAK) = PWAK(JLEN,1,IAK) &
        &  * ZDP(IMXKAK+1) / ZDP(IAK)
      ELSE 
        ZWAK(IAK) = 0_JPRB
      ENDIF
      ZDP(IAK)  = 2 * PRESO(JLEN,1,IAK) - ZDP(IAK-1)
    ENDDO
    ZWAK(1:IMXKAK) = ZWAK(1:IMXKAK) / SUM(ZWAK(1:IMXKAK))
    DEALLOCATE(ZDP)     
  ELSE 
    ZWAK(:) = PWAK(JLEN,1,:)
  ENDIF
  IF (IMXKAK > 0 ) THEN 
    IAK = 1 
    ! Constant value between the levels
    IF (CLVINT=='C' ) THEN 
      DO JLEVP=1, KFLEVG
        IF (PRESF5(JLEN,JLEVP) > PRESO(JLEN,1,IAK)) IAK = IAK + 1
        IF (IAK > KAK(JLEN,1)) IAK = KAK(JLEN,1)
        ZWAK_MOD(JLEN,JLEVP) = ZWAK(IAK)
      ENDDO
    ! logarithmic interpolation
    ELSEIF (CLVINT=='L' ) THEN 
      DO JLEVP=1, KFLEVG
        IF (PRESF5(JLEN,JLEVP) > PRESO(JLEN,1,IAK)) IAK = IAK + 1
        IF (IAK > IMXKAK) IAK = IMXKAK
        IF (IAK == 1 ) THEN 
          ZWAK_MOD(JLEN,JLEVP) = ZWAK(IAK)
        ELSEIF (PRESF5(JLEN,JLEVP) > ZMXPAK) THEN 
          ZWAK_MOD(JLEN,JLEVP) = ZWAK(IMXKAK)
        ELSE
          ZSLOPE = (ZWAK(IAK) - ZWAK(IAK-1)) &
          & / (LOG(PRESO(JLEN,1,IAK)) - LOG(PRESO(JLEN,1,IAK-1)))
          ZOFFSET = ZWAK(IAK) - ZSLOPE * LOG(PRESO(JLEN,1,IAK))
          ZWAK_MOD(JLEN,JLEVP) = ZSLOPE * LOG(PRESF5(JLEN,JLEVP)) + ZOFFSET
        ENDIF
      ENDDO
    ENDIF
  ENDIF
ENDDO
DEALLOCATE(ZWAK)

!*    2. GHG variables:
!        Interpolate model values to averaging kernel  pressures 
!        and calculate model equivalent of obs as SUM(pgrg*wak)


!*    2.1. Preparation (memory allocation)      

ALLOCATE(ZGEMS_Q5(KFLEVG))
ALLOCATE(ZWEIGHT(0:KFLEVG))
ALLOCATE(ZDP(0:KFLEVG))
ALLOCATE(ZGEMSMODELF(KFLEVG))
ALLOCATE(ZGEMSMODELH(0:KFLEVG))

DO JGEMS=1,YDGP5%NGEMS
  IF(YDGP5%GEMS_IGRIB(JGEMS)==KGRIBC) THEN

      IF(INPP+1 > KDPP) CALL ABOR1('GHG_AK_TL: KDPP EXCEEDED, GHG')
      INPP=INPP+1

      DO JLEN=1,KLEN

        IF (KAK(JLEN,1) > 0 ) THEN 
  
          ! Preparation (extraction of the data)

          ZGEMS_Q5(1:KFLEVG)=YDGP5%QF(JLEN,1:KFLEVG,IH)

          ! Delta P 

          ZDP(1:KFLEVG-1) = PRESF5(JLEN,2:KFLEVG) - PRESF5(JLEN,1:KFLEVG-1)
          ZDP(0) = PRESF5(JLEN,1)
          ZDP(KFLEVG) = PRESH5(JLEN,KFLEVG) - PRESF5(JLEN,KFLEVG)

          ! Weight with or without a priori information

          IF (LLAPAK(JLEN)) THEN   

            ! 1-Q at half levels (average)

            ZWEIGHT(1:KFLEVG) = 1.0_JPRB - ZGEMS_Q5(1:KFLEVG) 
            ZWEIGHT(1:KFLEVG-1) = 0.5_JPRB * &
              & (ZWEIGHT(1:KFLEVG-1) + ZWEIGHT(2:KFLEVG)) 
            ZWEIGHT(0) = 1.0_JPRB - 0.5_JPRB * ZGEMS_Q5(1) 
            ZWEIGHT(KFLEVG) = 1.0_JPRB - ZGEMS_Q5(KFLEVG) 

            ! Multiplication by delta P and normalisation

            ZWEIGHT(0:KFLEVG) = ZWEIGHT(0:KFLEVG) * ZDP(0:KFLEVG)
            ZWEIGHT(0:KFLEVG) = ZWEIGHT(0:KFLEVG) / SUM(ZWEIGHT(0:KFLEVG))

          ELSE 

            ZWEIGHT(1:KFLEVG) = ZDP(1:KFLEVG) * ZWAK_MOD(JLEN,1:KFLEVG)
            ZWEIGHT(0) = ZDP(0) * ZWAK_MOD(JLEN,1)
            ZWEIGHT(0:KFLEVG) = ZWEIGHT(0:KFLEVG) / SUM(ZWEIGHT(0:KFLEVG))
    
          ENDIF


          ! Intergration of the weighted model profile 

          DO JLEVP=0,KFLEVG
            ZGEMSMODELH(JLEVP) = PXGHG(JLEN,1,INPP)*ZWEIGHT(JLEVP)
          ENDDO

          ZGEMSMODELF(:) = 0.0_JPRB
          IF (LLAPAK(JLEN)) THEN   
            DO JLEVP=1,KFLEVG-1
              ZGEMSMODELF(JLEVP) = ZGEMSMODELF(JLEVP) &
                & + 0.5_JPRB * ZWAK_MOD(JLEN,JLEVP) * ZGEMSMODELH(JLEVP)
              ZGEMSMODELF(JLEVP+1) = ZGEMSMODELF(JLEVP+1) &
                & + 0.5_JPRB * ZWAK_MOD(JLEN,JLEVP+1) * ZGEMSMODELH(JLEVP)
            ENDDO
            ZGEMSMODELF(1) = ZGEMSMODELF(1) &
              & + 0.5_JPRB * ZWAK_MOD(JLEN,1) * ZGEMSMODELH(0)
            ZGEMSMODELF(KFLEVG)= ZGEMSMODELF(KFLEVG) &
              & + ZWAK_MOD(JLEN,KFLEVG) * ZGEMSMODELH(KFLEVG)
          ELSE
            DO JLEVP=1,KFLEVG-1
              ZGEMSMODELF(JLEVP) = ZGEMSMODELF(JLEVP) &
                & + 0.5_JPRB * ZGEMSMODELH(JLEVP)
              ZGEMSMODELF(JLEVP+1) = ZGEMSMODELF(JLEVP+1) &
                & + 0.5_JPRB * ZGEMSMODELH(JLEVP)
            ENDDO
            ZGEMSMODELF(1) = ZGEMSMODELF(1) &
              & + 0.5_JPRB * ZGEMSMODELH(0)
            ZGEMSMODELF(KFLEVG)= ZGEMSMODELF(KFLEVG) &
              & + ZGEMSMODELH(KFLEVG)
          ENDIF

          ! Model profile

          YDGP_AD%GEMS(JLEN,1:KFLEVG,IH,JGEMS) = &
            & YDGP_AD%GEMS(JLEN,1:KFLEVG,IH,JGEMS) + &
            & ZGEMSMODELF(1:KFLEVG)*ZMMR2VMR

        ENDIF

      ENDDO

  ENDIF
ENDDO

!*    3. Free memory

DEALLOCATE(ZGEMSMODELH)
DEALLOCATE(ZGEMSMODELF)
DEALLOCATE(ZDP)      
DEALLOCATE(ZGEMS_Q5)
DEALLOCATE(ZWEIGHT)
DEALLOCATE(ZWAK_MOD)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GHG_AK_AD',1,ZHOOK_HANDLE)

END SUBROUTINE GHG_AK_AD
