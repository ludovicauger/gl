SUBROUTINE SUJQSTD(PCOVT,PCOVV,PCOVD,K3D,PCOV3,YDERRMN)

!     Purpose.
!     --------
!       Compute model error standard deviations profiles
!       from input data.
!       Adapted from SUJBSTD.

!     Author.
!     -------
!       Yannick Tremolet
!       Original  : 12-May-2004

!     Modifications.
!     --------------
!        Y.Tremolet    21-Jul-2004 Use NSERR
!        K. Yessad (July 2014): Move some variables.
! ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMV  , ONLY : YRDIMV
USE YOMMP    , ONLY : YRMP
USE YOMLUN   , ONLY : NULOUT
USE YOMRIP   , ONLY : YRRIP
USE YOMVERT  , ONLY : YRVAB
USE YOMJQ    , ONLY : ERRMODMN_STRUCT, NLEVERR1, NLEVERR0
USE YOMMODERR, ONLY : ALPHAQ, NVE3D, NSERR, TSTEP_ERR, LSCALERR, &
 & ALPHAQ_T,ALPHAQ_D,ALPHAQ_V,ALPHAQ_Q,ALPHAQ_O 

! ------------------------------------------------------------------

IMPLICIT NONE
REAL(KIND=JPRB), INTENT(IN) :: PCOVT(YRDIMV%NFLEVG+1,YRDIMV%NFLEVG+1,0:NSERR)
REAL(KIND=JPRB), INTENT(IN) :: PCOVV(YRDIMV%NFLEVG,YRDIMV%NFLEVG,0:NSERR)
REAL(KIND=JPRB), INTENT(IN) :: PCOVD(YRDIMV%NFLEVG,YRDIMV%NFLEVG,0:NSERR)
INTEGER(KIND=JPIM), INTENT(IN) :: K3D
REAL(KIND=JPRB), INTENT(IN) :: PCOV3(YRDIMV%NFLEVG,YRDIMV%NFLEVG,0:NSERR,K3D)
TYPE(ERRMODMN_STRUCT), INTENT(INOUT) :: YDERRMN

! ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZVAR(YRDIMV%NFLEVG,3+K3D),ZSTD(YRDIMV%NFLEVG,3+K3D),ZLEV(YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZVARSP,ZSTDSP,ZA
INTEGER(KIND=JPIM) :: JL,JF,IL,J3D
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUJQSTD',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG, NFLEVL=>YRDIMV%NFLEVL, &
 & MYLEVS=>YRMP%MYLEVS, &
 & TSTEP=>YRRIP%TSTEP)
! ------------------------------------------------------------------

! Total standard deviations
DO JL=1,NFLEVG
  ZVAR(JL,1) = ALPHAQ_V * SQRT( SUM(PCOVV(JL,JL,:)) )
  ZVAR(JL,2) = ALPHAQ_D * SQRT( SUM(PCOVD(JL,JL,:)) )
  ZVAR(JL,3) = ALPHAQ_T * SQRT( SUM(PCOVT(JL,JL,:)) )
ENDDO
ZVARSP = ALPHAQ_T * SQRT( SUM(PCOVT(NFLEVG+1,NFLEVG+1,:)) )
DO J3D=1,K3D
  ZA=1.0_JPRB
  IF (J3D==1) ZA=ALPHAQ_Q  ! Not safe
  IF (J3D==2) ZA=ALPHAQ_O  ! Not safe
  DO JL=1,NFLEVG
    ZVAR(JL,3+J3D) = ZA * SQRT( SUM(PCOV3(JL,JL,:,J3D)) )
  ENDDO
ENDDO

! Scaling Jq standard deviations
DO JL=1,NFLEVG
  IF (JL<=NLEVERR1) THEN
    ZA=ALPHAQ
  ELSEIF (JL<NLEVERR0) THEN
    ZA=(REAL(NLEVERR0-JL,JPRB)/REAL(NLEVERR0-NLEVERR1,JPRB)) * ALPHAQ
  ELSE
    ZA=0.0_JPRB
  ENDIF
  WRITE(NULOUT,*)'SUJQSTD: jl,za=',jl,za
  DO JF=1,NVE3D
    ZSTD(JL,JF)=ZA*ZVAR(JL,JF)
  ENDDO
  ZLEV(JL)=ZA
ENDDO
! za is the same as for last level (ie surface)
ZSTDSP=ZA*ZVARSP

! Forcing in control space is per hour
IF (LSCALERR) THEN
  IF (TSTEP_ERR/=0.0_JPRB) THEN
    ZA = TSTEP_ERR/3600.0_JPRB
  ELSE
    ZA = TSTEP/3600.0_JPRB
  ENDIF
  ZSTD(:,:)=ZA*ZSTD(:,:)
  ZSTDSP=ZA*ZSTDSP
ENDIF

! Copy to proper arrays
ZA=EPSILON(ZA)*EPSILON(ZA)
WRITE(NULOUT,*)'SUJQSTD: Minimum acceptable standard deviation=',za
DO JL=1,NFLEVL
  IL=MYLEVS(JL)
  DO JF=1,NVE3D
    IF (ZSTD(IL,JF)>ZA) THEN
      YDERRMN%V3D(JL,JF)   =ZSTD(IL,JF)
      YDERRMN%V3DINV(JL,JF)=1.0_JPRB/ZSTD(IL,JF)
    ELSE
      YDERRMN%V3D(JL,JF)   =0.0_JPRB
      YDERRMN%V3DINV(JL,JF)=0.0_JPRB
    ENDIF
  ENDDO
  YDERRMN%VALPHA(JL)=ZLEV(IL)
ENDDO
IF (ZSTDSP>ZA) THEN
  YDERRMN%V2D(1)   =ZSTDSP
  YDERRMN%V2DINV(1)=1.0_JPRB/ZSTDSP
ELSE
  YDERRMN%V2D(1)   =0.0_JPRB
  YDERRMN%V2DINV(1)=0.0_JPRB
ENDIF
YDERRMN%VSURF=ZLEV(NFLEVG)

! Diagnostics
WRITE(NULOUT,*)'Jq vertical standard deviation profiles:'
WRITE(NULOUT,*)' Surf pressure : ',ZSTDSP*YRVAB%VP00
WRITE(NULOUT,*)'        Vor         Div          T           Q          O3'
DO JL=1,NFLEVG
  WRITE(NULOUT,'(I3,6(1X,G11.4))')jl,(ZSTD(jl,jf),jf=1,NVE3D),ZLEV(jl)
ENDDO

! ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUJQSTD',1,ZHOOK_HANDLE)
END SUBROUTINE SUJQSTD
