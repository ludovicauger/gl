SUBROUTINE SUJBCOVSIGNAL

!      SUJBCOVSIGNAL - Calculate the power spectrum of the raw field 
!      of background-error variances


!     Interface: CALL SUJBCOVSIGNAL
!     ---------
 
!     Author: 
!     -------
!      Laure Raynaud
!      Original   09-

!     Modifications.
!     --------------
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK
USE YOMMP0,   ONLY : NPROC
USE YOMLAP,   ONLY : YRLAP
USE YOMLUN,   ONLY : NULOUT   
USE YOMDIM,   ONLY : YRDIM
USE YOMDIMV,  ONLY : YRDIMV
USE YOMDIMF,  ONLY : YRDIMF
USE YOMGEM,   ONLY : YRGEM
USE YOMJG,    ONLY : JB_STRUCT
USE YOMMP,    ONLY : YRMP
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=)
USE MPL_MODULE

!     ------------------------------------------------------------------
 
IMPLICIT NONE
 
INTEGER(KIND=JPIM) :: j, j1, j2, JFIELD, JLEV, INM, IM, JN, JM, JIR, IOMASTER, IG, JFIE,&
& IPTJB, ifl, jmember, jdate, infcdiffs, inavg, IGPBLKS, JMLOC,ISP

INTEGER(KIND=JPIM), ALLOCATABLE :: IVSETSC2(:)

REAL(KIND=JPRB),ALLOCATABLE :: ZZP(:,:),ZDIV(:,:),ZSP3VAR_delta(:,:,:), ZSP2VAR_delta(:,:), &
& ZSP2MEM_delta(:,:,:),ZSP3MEM_delta(:,:,:,:), &
& ZGSP3VAR_delta(:,:,:), ZGSP2VAR_delta(:,:), & 
& ZSP2VARR_delta(:,:), ZSP2MEMR_delta(:,:,:)

REAL(KIND=JPRB),ALLOCATABLE :: ZGP3VAR_delta(:,:,:,:), ZGP2VAR_delta(:,:,:), &
& ZGP3MEM_delta(:,:,:,:,:), ZGP2MEM_delta(:,:,:,:)

REAL(KIND=JPRB) :: ZPA2JB(YRDIM%NSPEC2,YRDIMF%NS2D)
REAL(KIND=JPRB),ALLOCATABLE :: ZPS(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

 CHARACTER (LEN = 16) ::  clfile

!     ------------------------------------------------------------------

#include "dir_trans.h"
#include "inv_trans.h"
 
#include "gatherspa.intfb.h"
#include "readvec.intfb.h"
#include "balstat.intfb.h"
#include "balverti.intfb.h"
#include "balomega.intfb.h"
#include "balnonlin.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUJBCOVSIGNAL',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YRDIM%NPROMA, NRESOL=>YRDIM%NRESOL, NSMAX=>YRDIM%NSMAX, &
 & NSPEC2=>YRDIM%NSPEC2, NSPEC2G=>YRDIM%NSPEC2G, NUMP=>YRDIM%NUMP, &
 & NS2D=>YRDIMF%NS2D, NS3D=>YRDIMF%NS3D, &
 & NFLEVG=>YRDIMV%NFLEVG, NFLEVL=>YRDIMV%NFLEVL, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & MYMS=>YRLAP%MYMS, NASM0=>YRLAP%NASM0, NASM0G=>YRLAP%NASM0G, &
 & NBSETLEV=>YRMP%NBSETLEV, NBSETSP=>YRMP%NBSETSP, NPSP=>YRMP%NPSP)

!     ------------------------------------------------------------------

9990 FORMAT ('ALLOCATED MEMORY FOR FORECAST DIFFERENCES',8(1X,I8))

!       Allocate memory to store the vectors

INFCDIFFS = JB_STRUCT%WJBCONF%N_BGMEMBERS-1

ALLOCATE (ZSP3MEM_delta(NFLEVL,NSPEC2,NS3D,INFCDIFFS))
ALLOCATE (ZSP2MEM_delta(NSPEC2,NS2D,INFCDIFFS))
ALLOCATE(ZSP2MEMR_delta(NS2D,NSPEC2,INFCDIFFS))

IGPBLKS=(NGPTOT-1)/NPROMA+1

ALLOCATE(ZGP3MEM_delta(NPROMA,NFLEVL,NS3D,IGPBLKS,INFCDIFFS))
ALLOCATE(ZGP2MEM_delta(NPROMA,NS2D,IGPBLKS,INFCDIFFS))

ALLOCATE(ZGP3VAR_delta(NPROMA,NFLEVL,NS3D,IGPBLKS))
ALLOCATE(ZGP2VAR_delta(NPROMA,NS2D,IGPBLKS))

!       Calculate the background differences and the mean background difference

WRITE (NULOUT,*) 'Calculating background differences and the mean background difference'

ZSP3MEM_delta(:,:,:,:) = 0.0_JPRB
ZSP2MEM_delta(:,:,:) = 0.0_JPRB

JB_STRUCT%JB_DATA%SPJB = 0.0_JPRB
! ZPA2JB is always allocated while SPJB%SP2D is only present
! on procs that have surface pressure. It would be cleaner to
! do 2D work only on these procs... YT
ZPA2JB(:,:) = 0.0_JPRB

jdate=1

DO jmember=1,JB_STRUCT%WJBCONF%N_BGMEMBERS

  !   read a background state

  clfile = JB_STRUCT%WJBCONF%CINBGSTATES
  WRITE (clfile(7:16),'(''m'',I3.3,''_d'',I3.3,'' '')') jmember,jdate
 
  WRITE (NULOUT,*) 'reading member ',jmember,' from file ',clfile
  CALL READVEC(clfile)

  !   transform balanced surface pressure, temperature and divergence to unbalanced parts
    
  IF (.NOT.JB_STRUCT%CONFIG%LJB_UNIVARIATE) THEN
    IF (JB_STRUCT%CONFIG%LJB_OMEGA_BALANCE) THEN
      ALLOCATE (ZDIV(NFLEVL,NSPEC2))
      IF (.NOT.(ASSOCIATED(JB_STRUCT%JB_DATA%SPJB%VOR).AND. &
           &    ASSOCIATED(JB_STRUCT%JB_DATA%SPJB%T).AND. &
           &    ASSOCIATED(JB_STRUCT%JB_DATA%SPJB%DIV)     ) ) THEN
        CALL ABOR1('SUJBWAVGEN: JB_STRUCT%CONFIG%LJB_OMEGA_BALANCE REQUIRES VOR, T AND DIV IN JB')
      ENDIF

      CALL BALOMEGA (YRLAP,JB_STRUCT%JB_DATA%SPJB%VOR, &
                   & JB_STRUCT%JB_DATA%SPJB%T,ZDIV)
      JB_STRUCT%JB_DATA%SPJB%DIV(:,:) = &
                       & JB_STRUCT%JB_DATA%SPJB%DIV(:,:) - ZDIV(:,:)
 
      DEALLOCATE (ZDIV)
    ENDIF

    ALLOCATE (ZZP(NFLEVG,NSPEC2))

    IF (JB_STRUCT%CONFIG%LJB_NONLINEAR_BALANCE) THEN
      IF (.NOT.(ASSOCIATED(JB_STRUCT%JB_DATA%SPJB%VOR).AND. &
          &     ASSOCIATED(JB_STRUCT%JB_DATA%SPJB%DIV)     ) ) THEN
        CALL ABOR1('SUJBWAVGEN: BALSTAT REQUIRES VOR AND DIV IN JB')
      ENDIF
      CALL BALNONLIN(YRLAP,JB_STRUCT%JB_DATA%SPJB%VOR,ZZP)
    ELSE
      IF (.NOT.(ASSOCIATED(JB_STRUCT%JB_DATA%SPJB%VOR).AND.ASSOCIATED(JB_STRUCT%JB_DATA%SPJB%DIV))) THEN
        CALL ABOR1('SUJBWAVGEN: BALSTAT REQUIRES VOR AND DIV IN JB')
      ENDIF
      CALL BALSTAT (NFLEVL,NSMAX,MYMS,NASM0,NSPEC2, &
                  & JB_STRUCT%JB_DATA%SPJB%VOR,JB_STRUCT%JB_DATA%SPJB%DIV, &
                  & ZZP,JB_STRUCT%JB_DATA%BFACT1,JB_STRUCT%JB_DATA%BFACT2)
    ENDIF

    IF (.NOT.(ASSOCIATED(JB_STRUCT%JB_DATA%SPJB%T).AND. &
     & ASSOCIATED(JB_STRUCT%JB_DATA%SPJB%SP)     ) ) THEN
      CALL ABOR1('SUJBWAVGEN: BALVERTI REQUIRES T AND LNSP IN JB')
    ENDIF
    IF (NPSP==1) JB_STRUCT%JB_DATA%SPJB%SP2D=ZPA2JB
      CALL BALVERTI (YRLAP,ZZP,JB_STRUCT%JB_DATA%SPJB)
    IF (NPSP==1) ZPA2JB=JB_STRUCT%JB_DATA%SPJB%SP2D
      DEALLOCATE (ZZP)
  ENDIF

  !   save current background state

  IF (jmember<JB_STRUCT%WJBCONF%N_BGMEMBERS) THEN
    ifl = jmember
    ZSP3MEM_delta(:,:,:,ifl) = JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:)
    ZSP2MEM_delta(:,:,ifl) = ZPA2JB(:,:)
  ENDIF
    
  !   calculate difference from previous state, 

  IF (jmember>1) THEN
    inavg = jmember-1
    ifl = inavg

    ZSP3MEM_delta(:,:,:,ifl) = &
             & JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:) - ZSP3MEM_delta(:,:,:,ifl)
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
        IF (JN>JB_STRUCT%CONFIG%NSMAXT) THEN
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

  CALL INV_TRANS(PSPSC3A=ZSP3MEM_delta(:,:,:,ifl), &
      & PSPSC2=ZSP2MEMR_delta(:,:,ifl),&
      & KRESOL=NRESOL,KPROMA=NPROMA,KVSETSC3A=NBSETLEV,KVSETSC2=IVSETSC2, &
      & PGP3A=ZGP3MEM_delta(:,:,:,:,ifl),&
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

ZGP3VAR_delta(:,:,:,:)= &
        & ZGP3VAR_delta(:,:,:,:)/REAL(JB_STRUCT%WJBCONF%N_BGMEMBERS-1,JPRB)
ZGP2VAR_delta(:,:,:)= &
        & ZGP2VAR_delta(:,:,:)/REAL(JB_STRUCT%WJBCONF%N_BGMEMBERS-1,JPRB)

ZGP3VAR_delta=ZGP3VAR_delta*(JB_STRUCT%CONFIG%REDNMC**2)
ZGP2VAR_delta=ZGP2VAR_delta*(JB_STRUCT%CONFIG%REDNMC**2)

ALLOCATE(ZSP3VAR_delta(NFLEVL,NSPEC2,NS3D))
ALLOCATE(ZSP2VAR_delta(NS2D,NSPEC2))

ZSP3VAR_delta=0.0_JPRB
ZSP2VAR_delta=0.0_JPRB

! Transform gridpoint variances to spectral space

 CALL DIR_TRANS (PSPSC3A=ZSP3VAR_delta(:,:,:),PSPSC2=ZSP2VAR_delta(:,:),&
               & PGP3A=ZGP3VAR_delta(:,:,:,:),KRESOL=NRESOL,KPROMA=NPROMA, &
               & KVSETSC3A=NBSETLEV,KVSETSC2=IVSETSC2,&
               & PGP2=ZGP2VAR_delta(:,:,:))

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

  CALL GATHERSPA (ZGSP3VAR_delta,ZGSP2VAR_delta,ZSP3VAR_delta(:,:,:), &
               &  ZSP2VARR_delta(:,:))

ELSE

  ZGSP3VAR_delta=ZSP3VAR_delta
  ZGSP2VAR_delta=ZSP2VARR_delta

ENDIF

DEALLOCATE (ZSP3VAR_delta)
DEALLOCATE (ZSP2VAR_delta)
DEALLOCATE (ZSP2VARR_delta)

! Calculate the power spectrum

IOMASTER=1

ALLOCATE(ZPS(0:JB_STRUCT%CONFIG%NSMAXT))

DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
  IPTJB = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB

  IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
    
    clfile='power_signal_SP'
    OPEN(UNIT=60,FILE=clfile,FORM='FORMATTED')
   
    ZPS=0.0_JPRB
    DO JN=0,JB_STRUCT%CONFIG%NSMAXT   !_ Total wave number
      DO JM=-JN,JN 
        IF (JM < 0) THEN
          ISP = NASM0G(ABS(JM))+(JN-ABS(JM))*2+1
        ELSE
          ISP = NASM0G(JM)+(JN-JM)*2 
        ENDIF
        ZPS(JN)=ZPS(JN)+(1.0_JPRB+REAL(MIN(1,ABS(JM)),JPRB))&
            &*ZGSP2VAR_delta(ISP,IPTJB) 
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
      DO JN=0,JB_STRUCT%CONFIG%NSMAXT    !_ Total wave number
        DO JM=-JN,JN    !_ Zonal wave number
          IF (JM < 0) THEN
            ISP = NASM0G(ABS(JM))+(JN-ABS(JM))*2+1
          ELSE
            ISP = NASM0G(JM)+(JN-JM)*2 
          ENDIF
          ZPS(JN)=ZPS(JN)+(1.0_JPRB+REAL(MIN(1,ABS(JM)),JPRB))&
              &*ZGSP3VAR_delta(JLEV,ISP,IPTJB)    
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

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUJBCOVSIGNAL',1,ZHOOK_HANDLE)

END SUBROUTINE SUJBCOVSIGNAL
