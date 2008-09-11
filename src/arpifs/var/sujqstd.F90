SUBROUTINE SUJQSTD(PCOVT,PCOVV,PCOVD,PCOVQ,PCOVO,YDERRMN)

!     Purpose.
!     --------
!       Compute model error standard deviations profiles
!       from input data.
!       Adapted from SUJBSTD.

!     Author.
!     -------
!       Yannick Tremolet

!     Modifications.
!     --------------
!       Original  : 12-May-2004
!        Y.Tremolet    21-Jul-2004 Use NSERR
! ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMDIM  , ONLY: NFLEVG, NFLEVL
USE YOMMP   , ONLY: MYLEVS
USE YOMLUN  , ONLY: NULOUT
USE YOMDYN  , ONLY: TSTEP
USE YOMGEM  , ONLY: VP00
USE YOMJQ   , ONLY: ERRMODMN_STRUCT
USE YOMMODEL_ERROR, ONLY: ALPHAQ, NVE3D, NSERR, TSTEP_ERR, LSCALERR

IMPLICIT NONE
REAL(KIND=JPRB), INTENT(IN) :: PCOVT(NFLEVG+1,NFLEVG+1,0:NSERR)
REAL(KIND=JPRB), INTENT(IN) :: PCOVV(NFLEVG,NFLEVG,0:NSERR)
REAL(KIND=JPRB), INTENT(IN) :: PCOVD(NFLEVG,NFLEVG,0:NSERR)
REAL(KIND=JPRB), INTENT(IN) :: PCOVQ(NFLEVG,NFLEVG,0:NSERR)
REAL(KIND=JPRB), INTENT(IN) :: PCOVO(NFLEVG,NFLEVG,0:NSERR)
TYPE(ERRMODMN_STRUCT), INTENT(INOUT) :: YDERRMN

REAL(KIND=JPRB) :: ZVAR(NFLEVG,NVE3D),ZSTD(NFLEVG,NVE3D),ZVARSP,ZSTDSP,za
INTEGER(KIND=JPIM) :: jl,jf,il,ilevred
REAL(KIND=JPRB) :: ZHOOK_HANDLE,zalphaqmin,zalphaq

!     -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUJQSTD',0,ZHOOK_HANDLE)

! Total variances
DO jl=1,NFLEVG
  ZVAR(jl,1)=SUM(PCOVV(jl,jl,:))
  ZVAR(jl,2)=SUM(PCOVD(jl,jl,:))
  ZVAR(jl,3)=SUM(PCOVT(jl,jl,:))
  ZVAR(jl,4)=SUM(PCOVQ(jl,jl,:))
  ZVAR(jl,5)=SUM(PCOVO(jl,jl,:))
ENDDO
ZVARSP=SUM(PCOVT(NFLEVG+1,NFLEVG+1,:))

! Scaling Jq standard deviations
! ALPHAQ is reduced above level ilevred gradually to zalphaqmin
! to avoid too large model error increments at higher stratosphere
zalphaqmin=0.6
ilevred=20
DO jf=1,NVE3D
  DO jl=1,NFLEVG
    if (jl > ilevred .or. zalphaqmin >= ALPHAQ) then
      zalphaq=alphaq
    else
      zalphaq=zalphaqmin+real(jl,jprb)*(alphaq-zalphaqmin)/real(ilevred,jprb)
    endif
    ZSTD(jl,jf)=zALPHAQ*SQRT(ZVAR(jl,jf))
  ENDDO
ENDDO
ZSTDSP=ALPHAQ*SQRT(ZVARSP)

! Forcing in control space is per hour
IF (LSCALERR) THEN
  IF (TSTEP_ERR/=0.0_JPRB) THEN
    za = TSTEP_ERR/3600.0_JPRB
  ELSE
    za = TSTEP/3600.0_JPRB
  ENDIF
  ZSTD(:,:)=za*ZSTD(:,:)
  ZSTDSP=za*ZSTDSP
ENDIF

! Copy to proper arrays
DO jl=1,NFLEVL
  il=MYLEVS(jl)
  DO jf=1,NVE3D
    YDERRMN%V3D(jl,jf)=ZSTD(il,jf)
  ENDDO
ENDDO
YDERRMN%V2D(1)=ZSTDSP

! Diagnostics
WRITE(NULOUT,*)'Jq vertical standard deviation profiles:'
WRITE(NULOUT,*)' Surf pressure : ',ZSTDSP*VP00
WRITE(NULOUT,*)'        Vor         Div          T           Q          O3'
DO jl=1,NFLEVG
  WRITE(NULOUT,'(I3,5(1X,G11.4))')jl,(ZSTD(jl,jf),jf=1,NVE3D)
ENDDO

IF (LHOOK) CALL DR_HOOK('SUJQSTD',1,ZHOOK_HANDLE)
END SUBROUTINE SUJQSTD
