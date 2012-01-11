SUBROUTINE SUJBCOVSIGNAL

!      SUJBCOVSIGNAL - Calculate the power spectrum of the raw field 
!      of background-error variances


!     Interface: CALL SUJBCOVSIGNAL
!     ---------
 
!     Author: 
!     -------
!      Laure Raynaud

!     Modifications.
!     --------------
!      Original   09-
!     ------

!     ------------------------------------------------------------------

USE PARKIND1,   ONLY : JPIM     ,JPRB
USE YOMHOOK,    ONLY : LHOOK,   DR_HOOK
USE YOMCT0,     ONLY : NPROC
USE YOMLAP,     ONLY : NSPINDXG,NASM0,MYMS
USE YOMLUN,     ONLY : NULOUT   
USE YOMDIM,     ONLY : NFLEVL   ,NSMAX    ,NSPEC2, NSPEC2G, &
  & NS3D, NS2D, NPROMA, NFLEVG, NUMP
USE YOMGEM,     ONLY : NGPTOT
USE YOMJG,      ONLY : BFACT1,BFACT2,SPJB_VARS_INFO, N_SPJB_VARS,REDNMC,&
&LJB_OMEGA_BALANCE,LJB_NONLINEAR_BALANCE,LJB_UNIVARIATE, NSMAXT
USE YOMWAVELET, ONLY : CINBGSTATES  ,N_BGMEMBERS
USE YOMMP,      ONLY : NBSETLEV, NBSETSP,NPSP 
USE YOMSP,      ONLY : SPA2
USE YOMSPJB,    ONLY : SPJB 
USE SPECTRAL_FIELDS_MOD
USE MPL_MODULE

!     ------------------------------------------------------------------
 
IMPLICIT NONE
 
INTEGER(KIND=JPIM) :: j, j1, j2, JFIELD, JLEV, INM, IM, JN, JM, JIR, IOMASTER, IG, JFIE,&
& IPTJB, ifl, jmember, jdate, infcdiffs, inavg, NGPBLKS, JMLOC

INTEGER(KIND=JPIM), ALLOCATABLE :: IVSETSC2(:)

REAL(KIND=JPRB),ALLOCATABLE :: ZZP(:,:),ZDIV(:,:),ZSP3VAR_delta(:,:,:), ZSP2VAR_delta(:,:), &
& ZSP2MEM_delta(:,:,:),ZSP3MEM_delta(:,:,:,:), &
& ZGSP3VAR_delta(:,:,:), ZGSP2VAR_delta(:,:), & 
& ZSP2VARR_delta(:,:), ZSP2MEMR_delta(:,:,:)

REAL(KIND=JPRB),ALLOCATABLE :: ZGP3VAR_delta(:,:,:,:), ZGP2VAR_delta(:,:,:), &
& ZGP3MEM_delta(:,:,:,:,:), ZGP2MEM_delta(:,:,:,:)

REAL(KIND=JPRB) :: ZPA2JB(NSPEC2,NS2D)
REAL(KIND=JPRB),ALLOCATABLE :: ZPS(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

 CHARACTER (LEN = 16) ::  clfile

!     ------------------------------------------------------------------

INTERFACE
#include "dir_trans.h"
#include "inv_trans.h"
END INTERFACE
 
#include "gatherspa.intfb.h"
#include "readvec.intfb.h"
#include "balstat.intfb.h"
#include "balverti.intfb.h"
#include "balomega.intfb.h"
#include "balnonlin.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUJBCOVSIGNAL',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

9990 FORMAT ('ALLOCATED MEMORY FOR FORECAST DIFFERENCES',8(1X,I8))

!       Allocate memory to store the vectors

INFCDIFFS = N_BGMEMBERS-1

ALLOCATE (ZSP3MEM_delta(NFLEVL,NSPEC2,NS3D,INFCDIFFS))
ALLOCATE (ZSP2MEM_delta(NSPEC2,NS2D,INFCDIFFS))
ALLOCATE(ZSP2MEMR_delta(NS2D,NSPEC2,INFCDIFFS))

NGPBLKS=(NGPTOT-1)/NPROMA+1

ALLOCATE(ZGP3MEM_delta(NPROMA,NFLEVL,NS3D,NGPBLKS,INFCDIFFS))
ALLOCATE(ZGP2MEM_delta(NPROMA,NS2D,NGPBLKS,INFCDIFFS))

ALLOCATE(ZGP3VAR_delta(NPROMA,NFLEVL,NS3D,NGPBLKS))
ALLOCATE(ZGP2VAR_delta(NPROMA,NS2D,NGPBLKS))

!       Calculate the background differences and the mean background difference

WRITE (NULOUT,*) 'Calculating background differences and the mean background difference'

ZSP3MEM_delta(:,:,:,:) = 0.0_JPRB
ZSP2MEM_delta(:,:,:) = 0.0_JPRB

SPJB = 0.0_JPRB
! ZPA2JB is always allocated while SPJB%SP2D is only present
! on procs that have surface pressure. It would be cleaner to
! do 2D work only on these procs... YT
ZPA2JB(:,:) = 0.0_JPRB

jdate=1

DO jmember=1,N_BGMEMBERS

  !   read a background state

  clfile = CINBGSTATES
  WRITE (clfile(7:16),'(''m'',I3.3,''_d'',I3.3,'' '')') jmember,jdate
 
  WRITE (NULOUT,*) 'reading member ',jmember,' from file ',clfile
  CALL READVEC(clfile)

  !   transform balanced surface pressure, temperature and divergence to unbalanced parts
    
  IF (.NOT.LJB_UNIVARIATE) THEN
    IF (LJB_OMEGA_BALANCE) THEN
      ALLOCATE (ZDIV(NFLEVL,NSPEC2))
      IF (.NOT.(ASSOCIATED(SPJB%VOR).AND.ASSOCIATED(SPJB%TEM).AND. &
           &       ASSOCIATED(SPJB%DIV))) THEN
        CALL ABOR1('SUJBWAVGEN: LJB_OMEGA_BALANCE REQUIRES VOR, T AND DIV IN JB')
      ENDIF

      CALL BALOMEGA (SPJB%VOR,SPJB%TEM,ZDIV)
      SPJB%DIV(:,:) = SPJB%DIV(:,:) - ZDIV(:,:)
 
      DEALLOCATE (ZDIV)
    ENDIF

    ALLOCATE (ZZP(NFLEVG,NSPEC2))

    IF (LJB_NONLINEAR_BALANCE) THEN
      IF (.NOT.(ASSOCIATED(SPJB%VOR).AND.ASSOCIATED(SPJB%DIV))) THEN
        CALL ABOR1('SUJBWAVGEN: BALSTAT REQUIRES VOR AND DIV IN JB')
      ENDIF
      CALL BALNONLIN(SPJB%VOR,ZZP)
    ELSE
      IF (.NOT.(ASSOCIATED(SPJB%VOR).AND.ASSOCIATED(SPJB%DIV))) THEN
        CALL ABOR1('SUJBWAVGEN: BALSTAT REQUIRES VOR AND DIV IN JB')
      ENDIF
      CALL BALSTAT (NFLEVL,NSMAX,NASM0,NSPEC2,SPJB%VOR,SPJB%DIV, &
                    & ZZP,BFACT1,BFACT2)
    ENDIF

    IF (.NOT.(ASSOCIATED(SPJB%TEM).AND.ASSOCIATED(SPJB%SPR))) THEN
      CALL ABOR1('SUJBWAVGEN: BALVERTI REQUIRES T AND LNSP IN JB')
    ENDIF
    IF (NPSP==1) SPJB%SP2D=ZPA2JB
      CALL BALVERTI (ZZP,SPJB)
    IF (NPSP==1) ZPA2JB=SPJB%SP2D
      DEALLOCATE (ZZP)
  ENDIF

  !   save current background state

  IF (jmember<N_BGMEMBERS) THEN
    ifl = jmember
    ZSP3MEM_delta(:,:,:,ifl) = SPJB%SP3D(:,:,:)
    ZSP2MEM_delta(:,:,ifl) = ZPA2JB(:,:)
  ENDIF
    
  !   calculate difference from previous state, 

  IF (jmember>1) THEN
    inavg = jmember-1
    ifl = inavg

    ZSP3MEM_delta(:,:,:,ifl) = SPJB%SP3D(:,:,:) - ZSP3MEM_delta(:,:,:,ifl)
    ZSP2MEM_delta(:,:,ifl) = ZPA2JB(:,:) - ZSP2MEM_delta(:,:,ifl)
      
  ENDIF
ENDDO

! to avoid aliasing : pad with 0
DO j=1,INFCDIFFS
  ifl=j
  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    DO JIR=0,MIN(1,IM)
      DO JN=IM,NSMAX
        INM = NASM0(IM)+(JN-IM)*2+JIR  
        IF (JN>NSMAXT) THEN
          ZSP3MEM_delta(1:NFLEVL,INM,1:NS3D,ifl)=0.0_JPRB
          ZSP2MEM_delta(INM,1:NS2D,ifl)=0.0_JPRB
        ENDIF
      ENDDO
    ENDDO
  ENDDO
ENDDO


WRITE (NULOUT,*) 'Calculate sample spectral variances'

ZGP3MEM_delta=0.0_JPRB
ZGP2MEM_delta=0.0_JPRB
ZSP2MEMR_delta=0.0_JPRB
ZGP3VAR_delta=0.0_JPRB
ZGP2VAR_delta=0.0_JPRB

! Transform bkg members from spectral to gridpoint space

!     Calculate IVSETSC (The distribution over B-sets)

ALLOCATE (IVSETSC2(NS2D))

IG=0
DO JFIE=1,NS2D
  IVSETSC2(IG+1) = NBSETSP
  IG=IG+1
ENDDO

DO j=1,INFCDIFFS
  ifl = j
  DO j1=1,NS2D
    DO j2=1,NSPEC2
      ZSP2MEMR_delta(j1,j2,ifl)=ZSP2MEM_delta(j2,j1,ifl)
    ENDDO
  ENDDO

  CALL INV_TRANS(PSPSC3A=ZSP3MEM_delta(:,:,:,ifl),PSPSC2=ZSP2MEMR_delta(:,:,ifl),&
      & KPROMA=NPROMA,KVSETSC3A=NBSETLEV,KVSETSC2=IVSETSC2,PGP3A=ZGP3MEM_delta(:,:,:,:,ifl),&
      & PGP2=ZGP2MEM_delta(:,:,:,ifl))

ENDDO

DEALLOCATE (ZSP3MEM_delta)
DEALLOCATE (ZSP2MEM_delta)
DEALLOCATE (ZSP2MEMR_delta)

! Calculate gridpoint variances

DO jmember=1,INFCDIFFS
  ifl = jmember
  ZGP3VAR_delta(:,:,:,:)=ZGP3VAR_delta(:,:,:,:)+&
    & ZGP3MEM_delta(:,:,:,:,ifl)*ZGP3MEM_delta(:,:,:,:,ifl)
  ZGP2VAR_delta(:,:,:)=ZGP2VAR_delta(:,:,:)+&
    & ZGP2MEM_delta(:,:,:,ifl)*ZGP2MEM_delta(:,:,:,ifl)
ENDDO

DEALLOCATE (ZGP3MEM_delta)
DEALLOCATE (ZGP2MEM_delta)

ZGP3VAR_delta(:,:,:,:)=ZGP3VAR_delta(:,:,:,:)/REAL(N_BGMEMBERS-1,JPRB)
ZGP2VAR_delta(:,:,:)=ZGP2VAR_delta(:,:,:)/REAL(N_BGMEMBERS-1,JPRB)

ZGP3VAR_delta=ZGP3VAR_delta*(REDNMC**2)
ZGP2VAR_delta=ZGP2VAR_delta*(REDNMC**2)

ALLOCATE(ZSP3VAR_delta(NFLEVL,NSPEC2,NS3D))
ALLOCATE(ZSP2VAR_delta(NS2D,NSPEC2))

ZSP3VAR_delta=0.0_JPRB
ZSP2VAR_delta=0.0_JPRB

! Transform gridpoint variances to spectral space

 CALL DIR_TRANS(PSPSC3A=ZSP3VAR_delta(:,:,:),PSPSC2=ZSP2VAR_delta(:,:),&
&PGP3A=ZGP3VAR_delta(:,:,:,:),KPROMA=NPROMA,KVSETSC3A=NBSETLEV,KVSETSC2=IVSETSC2,&
&PGP2=ZGP2VAR_delta(:,:,:))

ZSP3VAR_delta(:,:,:)=ZSP3VAR_delta(:,:,:)*ZSP3VAR_delta(:,:,:)
ZSP2VAR_delta(:,:)=ZSP2VAR_delta(:,:)*ZSP2VAR_delta(:,:)

DEALLOCATE (ZGP3VAR_delta)
DEALLOCATE (ZGP2VAR_delta)

DEALLOCATE (IVSETSC2)

ALLOCATE (ZGSP3VAR_delta(NFLEVG,NSPEC2G,NS3D))
ALLOCATE (ZGSP2VAR_delta(NSPEC2G,NS2D))
ALLOCATE (ZSP2VARR_delta(NSPEC2,NS2D))

ZGSP3VAR_delta=0.0_JPRB
ZGSP2VAR_delta=0.0_JPRB
ZSP2VARR_delta=0.0_JPRB

DO j1=1,NS2D
  DO j2=1,NSPEC2
    ZSP2VARR_delta(j2,j1)=ZSP2VAR_delta(j1,j2)
  ENDDO
ENDDO

IF (NPROC > 1) THEN

  CALL GATHERSPA(ZGSP3VAR_delta,ZGSP2VAR_delta,ZSP3VAR_delta(:,:,:),ZSP2VARR_delta(:,:))

ELSE

  ZGSP3VAR_delta=ZSP3VAR_delta
  ZGSP2VAR_delta=ZSP2VARR_delta

ENDIF

DEALLOCATE (ZSP3VAR_delta)
DEALLOCATE (ZSP2VAR_delta)
DEALLOCATE (ZSP2VARR_delta)

! Calculate the power spectrum

IOMASTER=1

ALLOCATE(ZPS(0:NSMAXT))

DO JFIELD=1,N_SPJB_VARS
  IPTJB = SPJB_VARS_INFO(JFIELD)%IPTJB

  IF (SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
    
    clfile='power_signal_SP'
    OPEN(UNIT=60,FILE=clfile,FORM='FORMATTED')
   
    ZPS=0.0_JPRB
    INM=0
    DO JN=0,NSMAXT   !_ Total wave number
      DO JM=-JN,JN 
        INM=INM+1
        ZPS(JN)=ZPS(JN)+(1.0_JPRB+REAL(MIN(1,ABS(JM)),JPRB))&
            &*ZGSP2VAR_delta(NSPINDXG(INM),IPTJB) 
      ENDDO
      WRITE(60,*)ZPS(JN) 
    ENDDO

    CLOSE(60)

  ELSE

    IF (JFIELD==1) THEN
      clfile='power_signal_VO'
    ELSEIF (JFIELD==2) THEN
      clfile='power_signal_D'
    ELSEIF (JFIELD==3) THEN
      clfile='power_signal_T'
    ELSEIF (JFIELD==5) THEN
      clfile='power_signal_Q'
    ENDIF

    OPEN(UNIT=60,FILE=TRIM(clfile),FORM='FORMATTED')

    DO JLEV=1,NFLEVG

      WRITE(60,*)JLEV

      ZPS=0.0_JPRB
      INM=0
      DO JN=0,NSMAXT    !_ Total wave number
        DO JM=-JN,JN    !_ Zonal wave number
          INM=INM+1
          ZPS(JN)=ZPS(JN)+(1.0_JPRB+REAL(MIN(1,ABS(JM)),JPRB))&
              &*ZGSP3VAR_delta(JLEV,NSPINDXG(INM),IPTJB)    
        ENDDO
        
        WRITE(60,*)ZPS(JN)
       
      ENDDO
    ENDDO 
    
    CLOSE(60)

  ENDIF
ENDDO

DEALLOCATE (ZGSP3VAR_delta)
DEALLOCATE (ZGSP2VAR_delta)
DEALLOCATE (ZPS)

IF (LHOOK) CALL DR_HOOK('SUJBCOVSIGNAL',1,ZHOOK_HANDLE)

END SUBROUTINE SUJBCOVSIGNAL
