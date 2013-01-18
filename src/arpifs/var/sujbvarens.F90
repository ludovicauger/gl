SUBROUTINE SUJBVARENS

!      SUJBVARENS - Calculate and filter ensemble bg variances


!     Interface: CALL SUJBVARENS
!     ---------
 
!     Author: Laure Raynaud '09

!     ------
!     Modifications.
!     --------------
!      Original   09-
!      Modified   09-11-25 S.Martinez - Fix norms violations
!      Modified   11-01-06 L.Berre    - cleaning (e.g. use of IPTJBPS)

!     ------------------------------------------------------------------

USE PARKIND1,   ONLY : JPIM     ,JPRB
USE YOMHOOK,    ONLY : LHOOK,   DR_HOOK
USE YOMCST,     ONLY : RPI
USE YOMCT0B,    ONLY : LECMWF
USE YOMLAP,     ONLY : NASM0,MYMS
USE YOMLUN,     ONLY : NULOUT   
USE YOMDIM,     ONLY : NFLEVL   ,NSMAX    ,NSPEC2,  &
  & NS3D, NS2D, NPROMA, NFLEVG, NUMP
USE YOMGEM,     ONLY : NGPTOT, VBH, VAH 
USE YOMGRB,     ONLY : NGRBVO, NGRBT
USE YOM_GRIB_CODES , ONLY : NGRBUCTP, NGRBUCLN, NGRBUCDV
USE YOMJG,      ONLY : BFACT1,BFACT2,SPJB_VARS_INFO,N_SPJB_VARS,LFLTBGVARENS,&
& LJB_OMEGA_BALANCE,LJB_NONLINEAR_BALANCE,LJB_UNIVARIATE,NSMAXT,NFLEVTR
USE YOMWAVELET, ONLY : CINBGSTATES  ,N_BGMEMBERS
USE YOMMP,      ONLY : NBSETLEV, NBSETSP, NPSP, MYPROC
USE YOMSPJB,    ONLY : SPJB
USE SPECTRAL_FIELDS_MOD
USE MPL_MODULE


!     ------------------------------------------------------------------
 
IMPLICIT NONE
 
INTEGER(KIND=JPIM) :: j, j2, JFIELD, JLEV, INM, IG, IM, JN, JFIE, &
& IPTJB, jmember, jdate, IGPBLKS, IOMASTER, JMLOC, JIR, IPTJBVO, IPTJBT,&
& IPTJBPS, ITRUNC_PS
INTEGER(KIND=JPIM),ALLOCATABLE :: ITRUNC(:,:),ITRUNC_MODEL(:,:)

INTEGER(KIND=JPIM), ALLOCATABLE :: IVSETSC2(:)

REAL(KIND=JPRB),ALLOCATABLE :: ZZP(:,:), ZDIV(:,:),&
& ZSP3VAR_epsilon(:,:,:), ZSP2VAR_epsilon(:,:),&
& ZSP2MEM_epsilon(:,:,:), ZSP2MEMR_epsilon(:,:,:), ZSP3MEM_epsilon(:,:,:,:),&
& ZSP3MEAN(:,:,:), ZSP2MEAN(:,:)

REAL(KIND=JPRB),ALLOCATABLE :: ZGP3VAR_epsilon(:,:,:,:), ZGP2VAR_epsilon(:,:,:),&
& ZGP3MEM_epsilon(:,:,:,:,:), ZGP2MEM_epsilon(:,:,:,:)

REAL(KIND=JPRB),ALLOCATABLE :: ZTRUNC_MODEL(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZPS(:),ZPSTD(:),ZPSSOURCE(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZFILT(:)
REAL(KIND=JPRB) :: ZPREF
!REAL(KIND=JPRB) :: ZPA2JB(NSPEC2,NS2D)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

 CHARACTER (LEN = 16) ::  clfile

!     ------------------------------------------------------------------

INTERFACE
#include "dir_trans.h"
#include "inv_trans.h"
END INTERFACE

#include "intavg.h"
 
#include "readvec.intfb.h"
#include "balstat.intfb.h"
#include "balverti.intfb.h"
#include "balomegatl.intfb.h"
#include "balnonlintl.intfb.h"
#include "fltbgvarens.intfb.h"
#include "writestd.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUJBVARENS',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

9990 FORMAT ('ALLOCATED MEMORY FOR FORECAST DIFFERENCES',8(1X,I8))

!       Allocate memory to store the vectors

ALLOCATE (ZSP3MEM_epsilon(NFLEVL,NSPEC2,NS3D,N_BGMEMBERS))
ALLOCATE (ZSP2MEM_epsilon(NSPEC2,NS2D,N_BGMEMBERS))

ALLOCATE (ZSP3MEAN(NFLEVL,NSPEC2,NS3D))
ALLOCATE (ZSP2MEAN(NSPEC2,NS2D))

IGPBLKS=(NGPTOT-1)/NPROMA+1

ALLOCATE(ZSP2MEMR_epsilon(NS2D,NSPEC2,N_BGMEMBERS))

ALLOCATE(ZGP3MEM_epsilon(NPROMA,NFLEVL,NS3D,IGPBLKS,N_BGMEMBERS))
ALLOCATE(ZGP2MEM_epsilon(NPROMA,NS2D,IGPBLKS,N_BGMEMBERS))

ALLOCATE(ZGP3VAR_epsilon(NPROMA,NFLEVL,NS3D,IGPBLKS))
ALLOCATE(ZGP2VAR_epsilon(NPROMA,NS2D,IGPBLKS))

ALLOCATE(ZSP3VAR_epsilon(NFLEVL,NSPEC2,NS3D))
ALLOCATE(ZSP2VAR_epsilon(NS2D,NSPEC2))

IPTJBPS = HUGE(IPTJBPS)
IPTJBVO = HUGE(IPTJBVO)
IPTJBT  = HUGE(IPTJBT)

DO JFIELD=1,N_SPJB_VARS
  IF (SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
    IPTJBPS = SPJB_VARS_INFO(JFIELD)%IPTJB
  ELSEIF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBVO) THEN
    IPTJBVO = SPJB_VARS_INFO(JFIELD)%IPTJB
  ELSEIF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBT) THEN
    IPTJBT  = SPJB_VARS_INFO(JFIELD)%IPTJB
  ENDIF
ENDDO

! Using the index IPTJBPS is (sometimes) important to ensure that
! significant calculations are applied only to Surface Pressure in SP2 arrays
! (instead of applying them also to the "Orography part" of SP2 arrays)
!
WRITE (NULOUT,*) 'IPTJBPS=',IPTJBPS

!       Calculate the background perturbations

WRITE (NULOUT,*) 'Calculating background differences and the mean background difference'

ZSP3MEM_epsilon(:,:,:,:) = 0.0_JPRB
ZSP2MEM_epsilon(:,:,:) = 0.0_JPRB

SPJB = 0.0_JPRB
! ZPA2JB is always allocated while SPJB%SP2D is only present
! on procs that have surface pressure. It would be cleaner to
! do 2D work only on these procs... YT
!ZPA2JB(:,:) = 0.0_JPRB

ZSP3MEAN(:,:,:) = 0.0_JPRB
ZSP2MEAN(:,:) = 0.0_JPRB

jdate=1

DO jmember=1,N_BGMEMBERS

        !   read a background state

  clfile = CINBGSTATES
  WRITE (clfile(7:16),'(''m'',I3.3,''_d'',I3.3,'' '')') jmember,jdate
 
  WRITE (NULOUT,*) 'reading member ',jmember,' from file ',clfile
  
  CALL READVEC(clfile)
  
        !   save current background state
        !   calculate ensemble mean

  ZSP3MEM_epsilon(:,:,:,jmember) = JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:)
  IF (NPSP==1) ZSP2MEM_epsilon(:,:,jmember)   = JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)
  ZSP3MEAN(:,:,:) = ZSP3MEAN(:,:,:) + &
&            ZSP3MEM_epsilon(:,:,:,jmember)/REAL(JB_STRUCT%WJBCONF%N_BGMEMBERS,JPRB)
  ZSP2MEAN(:,IPTJBPS) = ZSP2MEAN(:,IPTJBPS) + &
&                ZSP2MEM_epsilon(:,IPTJBPS,jmember)/REAL(JB_STRUCT%WJBCONF%N_BGMEMBERS,JPRB)

ENDDO

! Calculate differences to the mean

DO jmember=1,N_BGMEMBERS
  ZSP3MEM_epsilon(:,:,:,jmember) = ZSP3MEM_epsilon(:,:,:,jmember) - ZSP3MEAN(:,:,:)
  ZSP2MEM_epsilon(:,IPTJBPS,jmember) = ZSP2MEM_epsilon(:,IPTJBPS,jmember) - ZSP2MEAN(:,IPTJBPS)

! to avoid aliasing pad with 0

  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    DO JIR=0,MIN(1,IM)
      DO JN=IM,NSMAX
        INM  = NASM0(IM)+(JN-IM)*2+JIR  
        IF (JN>NSMAXT) THEN
          ZSP3MEM_epsilon(1:NFLEVL,INM,1:NS3D,jmember)=0.0_JPRB
          ZSP2MEM_epsilon(INM,1:NS2D,jmember)=0.0_JPRB
        ENDIF
      ENDDO
    ENDDO
  ENDDO

  SPJB%SP3D(:,:,:) = ZSP3MEM_epsilon(:,:,:,jmember)
  IF (NPSP==1) SPJB%SP2D(:,:) = ZSP2MEM_epsilon(:,:,jmember)
  
  !   Apply the TL balance operator

  IF (.NOT.LJB_UNIVARIATE) THEN
    IF (LJB_OMEGA_BALANCE) THEN
      ALLOCATE (ZDIV(NFLEVL,NSPEC2))
      IF (.NOT.(ASSOCIATED(SPJB%VOR).AND.ASSOCIATED(SPJB%TEM).AND. &
          &       ASSOCIATED(SPJB%DIV))) THEN
        CALL ABOR1('SUJBVARENS: LJB_OMEGA_BALANCE REQUIRES VOR, T AND DIV IN JB')
      ENDIF
      CALL BALOMEGATL (SPJB%VOR,SPJB%TEM,ZSP3MEAN(:,:,IPTJBVO), &
              & ZSP3MEAN(:,:,IPTJBT),ZDIV)
      SPJB%DIV(:,:) = SPJB%DIV(:,:) - ZDIV(:,:)
      DEALLOCATE (ZDIV)
    ENDIF
 
    ALLOCATE (ZZP(NFLEVG,NSPEC2))
    IF (LJB_NONLINEAR_BALANCE) THEN
      IF (.NOT.(ASSOCIATED(SPJB%VOR))) THEN
        CALL ABOR1('SUJBVARENS: BALNONLINTL REQUIRES VORTICITY IN JB')
      ENDIF
      CALL BALNONLINTL(SPJB%VOR,ZSP3MEAN(:,:,IPTJBVO),ZZP)
    ELSE
      IF (.NOT.(ASSOCIATED(SPJB%VOR).AND.ASSOCIATED(SPJB%DIV))) THEN
        CALL ABOR1('SUJBVARENS: BALSTAT REQUIRES VOR AND DIV IN JB')
      ENDIF
      CALL BALSTAT (NFLEVL,NSMAX,NASM0,NSPEC2,SPJB%VOR,SPJB%DIV, &
                     & ZZP,BFACT1,BFACT2)
    ENDIF
 
    IF (.NOT.ASSOCIATED(SPJB%TEM).OR. &
           & (NPSP==1.AND..NOT.ASSOCIATED(SPJB%SPR))) THEN
      CALL ABOR1('SUJBVARENS: BALVERTI REQUIRES T AND LNSP IN JB')
    ENDIF
    CALL BALVERTI (ZZP,SPJB)
  
    DEALLOCATE (ZZP)
  ENDIF

  ZSP3MEM_epsilon(:,:,:,jmember) = SPJB%SP3D(:,:,:)
  IF (NPSP==1) ZSP2MEM_epsilon(:,:,jmember) = SPJB%SP2D(:,:)

ENDDO

DEALLOCATE (ZSP3MEAN)
DEALLOCATE (ZSP2MEAN)

ZSP2MEMR_epsilon=0.0_JPRB

ZGP3MEM_epsilon=0.0_JPRB
ZGP2MEM_epsilon=0.0_JPRB
ZGP3VAR_epsilon=0.0_JPRB
ZGP2VAR_epsilon=0.0_JPRB

! Transform bkg members from spectral to gridpoint space

!     Calculate IVSETSC (The distribution over B-sets)

ALLOCATE (IVSETSC2(NS2D))

IG=0
DO JFIE=1,NS2D
  IVSETSC2(IG+1) = NBSETSP
  IG=IG+1
ENDDO

DO jmember=1,N_BGMEMBERS
  DO j2=1,NSPEC2
    ZSP2MEMR_epsilon(IPTJBPS,j2,jmember)=ZSP2MEM_epsilon(j2,IPTJBPS,jmember)
  ENDDO
  CALL INV_TRANS(PSPSC3A=ZSP3MEM_epsilon(:,:,:,jmember),PSPSC2=ZSP2MEMR_epsilon(:,:,jmember),&
      & KPROMA=NPROMA,KVSETSC3A=NBSETLEV,KVSETSC2=IVSETSC2,PGP3A=ZGP3MEM_epsilon(:,:,:,:,jmember),&
      & PGP2=ZGP2MEM_epsilon(:,:,:,jmember))
ENDDO

DEALLOCATE (ZSP3MEM_epsilon)
DEALLOCATE (ZSP2MEM_epsilon)
DEALLOCATE (ZSP2MEMR_epsilon)
 
! Calculate gridpoint variances

DO jmember=1,N_BGMEMBERS
  ZGP3VAR_epsilon(:,:,:,:)        =ZGP3VAR_epsilon(:,:,:,:)+&
& ZGP3MEM_epsilon(:,:,:,:,jmember)*ZGP3MEM_epsilon(:,:,:,:,jmember)
  ZGP2VAR_epsilon(:,:,:)          =ZGP2VAR_epsilon(:,:,:)+&
& ZGP2MEM_epsilon(:,:,:,jmember)  *ZGP2MEM_epsilon(:,:,:,jmember)
ENDDO

DEALLOCATE (ZGP3MEM_epsilon)
DEALLOCATE (ZGP2MEM_epsilon)

ZGP3VAR_epsilon(:,:,:,:)=ZGP3VAR_epsilon(:,:,:,:)/REAL(N_BGMEMBERS-1,JPRB)
ZGP2VAR_epsilon(:,:,:)  =ZGP2VAR_epsilon(:,:,:)  /REAL(N_BGMEMBERS-1,JPRB)

! Transform gridpoint variances to spectral space

ZSP3VAR_epsilon=0.0_JPRB
ZSP2VAR_epsilon=0.0_JPRB

 CALL DIR_TRANS(PSPSC3A=ZSP3VAR_epsilon(:,:,:),PSPSC2=ZSP2VAR_epsilon(:,:),&
&KPROMA=NPROMA,KVSETSC3A=NBSETLEV,KVSETSC2=IVSETSC2,PGP3A=ZGP3VAR_epsilon(:,:,:,:),&
&PGP2=ZGP2VAR_epsilon(:,:,:))

DEALLOCATE (ZGP3VAR_epsilon)
DEALLOCATE (ZGP2VAR_epsilon)

DEALLOCATE (IVSETSC2)

! ---------------------------------------------------
! Filter the raw ensemble variances in spectral space
! ---------------------------------------------------
  
IF (LFLTBGVARENS) THEN

  ALLOCATE(ZFILT(0:NSMAX))
  ALLOCATE(ITRUNC(NFLEVTR,NS3D))

  ZFILT=0.0_JPRB
  ITRUNC=42_JPIM
  ITRUNC_PS=42_JPIM
  ! This initialization value 42 is chosen so that if there is a problem in retrieving
  ! ITRUNC, the filtering will be performed at truncation 42, which is known to work 
  ! quite well 

  ! Call to subroutine FLTBGVARENS which retrieves the objective truncations from an ascii file
  CALL FLTBGVARENS(ITRUNC,ITRUNC_PS)
  
  
  

  ! Vertical interpolation of the truncation profiles
  IOMASTER=1
  ZPREF=101325._JPRB

  IF (NFLEVTR /= NFLEVL) THEN
    ALLOCATE(ITRUNC_MODEL(NFLEVL,NS3D))
    ALLOCATE(ZPSTD(NFLEVL))

    ITRUNC_MODEL=42_JPIM
    ZPSTD=0.0_JPRB

    DO JLEV=1,NFLEVL
      ZPSTD(JLEV)=VAH(JLEV)+VBH(JLEV)*ZPREF
    ENDDO
    
    clfile='std_pressure_L60'
    ALLOCATE(ZPS(NFLEVTR))
    IF (MYPROC==IOMASTER .OR. .NOT.LECMWF) THEN
      OPEN(UNIT=60,FILE=TRIM(clfile),FORM='FORMATTED',ACCESS='SEQUENTIAL',STATUS='OLD')
      DO j=1,NFLEVTR
        READ(60,*)ZPS(j)
      ENDDO
      CLOSE(60)
    ENDIF
  
    ALLOCATE(ZPSSOURCE(NFLEVTR,NS3D))
    DO JFIELD=1,N_SPJB_VARS
      IPTJB = SPJB_VARS_INFO(JFIELD)%IPTJB
      IF ((SPJB_VARS_INFO(JFIELD)%L_IN_SPA3) .OR. (SPJB_VARS_INFO(JFIELD)%L_IN_SPGFL)) THEN
        ZPSSOURCE(:,IPTJB)=ZPS
      ENDIF
    ENDDO
    DEALLOCATE(ZPS)

    ALLOCATE(ZTRUNC_MODEL(NFLEVL,NS3D))
    CALL INTAVG(ZPSSOURCE,REAL(ITRUNC,JPRB),NFLEVTR,NFLEVTR,NS3D,NFLEVL,ZPSTD,ZTRUNC_MODEL)

    ITRUNC_MODEL=NINT(ZTRUNC_MODEL,JPIM)
    
    DEALLOCATE(ZPSTD)
    DEALLOCATE(ZPSSOURCE)
    DEALLOCATE(ZTRUNC_MODEL)

  ELSE
    ALLOCATE(ITRUNC_MODEL(NFLEVL,NS3D))
    ITRUNC_MODEL=ITRUNC
  ENDIF
  DEALLOCATE(ITRUNC)
  
  ! Apply the filter to ensemble spectral variances
  
  DO JFIELD=1,N_SPJB_VARS
    
    IPTJB = SPJB_VARS_INFO(JFIELD)%IPTJB
    IF (SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
          DO JIR=0,MIN(1,IM)
            DO JN=IM,NSMAX
              INM  = NASM0(IM)+(JN-IM)*2+JIR  
              IF (JN<(NSMAXT+1)) THEN
                ZFILT(JN)=COS(0.5_JPRB*RPI*REAL(MIN(JN,ITRUNC_PS),JPRB)/REAL(ITRUNC_PS, &
                             & JPRB))**2 
                ZSP2VAR_epsilon(IPTJB,INM)=ZFILT(JN)*ZSP2VAR_epsilon(IPTJB,INM)
              ELSE
                ZSP2VAR_epsilon(IPTJB,INM)=0.0_JPRB
              ENDIF
          ENDDO
        ENDDO
      ENDDO
    
    ELSE
      DO JLEV=1,NFLEVL
        DO JMLOC=1,NUMP
          IM=MYMS(JMLOC)
          DO JIR=0,MIN(1,IM)
            DO JN=IM,NSMAX
              ZFILT(JN)=COS(0.5_JPRB*RPI*REAL(MIN(JN,ITRUNC_MODEL(JLEV,IPTJB)),JPRB)/REAL(ITRUNC_MODEL(JLEV,IPTJB), &
                             & JPRB))**2 
              INM  = NASM0(IM)+(JN-IM)*2+JIR  
              IF (JN<(NSMAXT+1)) THEN
                ZSP3VAR_epsilon(JLEV,INM,IPTJB)=ZFILT(JN)*ZSP3VAR_epsilon(JLEV,INM,IPTJB)
              ELSE
                ZSP3VAR_epsilon(JLEV,INM,IPTJB)=0.0_JPRB
              ENDIF
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDIF

  ENDDO

  DEALLOCATE(ZFILT)
  DEALLOCATE(ITRUNC_MODEL)

  ! Write the filtered std in a GRIB file
  clfile='filtered_std_ens'

  CALL WRITESTD(ZSP3VAR_epsilon(:,:,:),ZSP2VAR_epsilon(:,:),NGRBUCDV,NGRBUCTP,NGRBUCLN,clfile)
    
ENDIF

DEALLOCATE (ZSP3VAR_epsilon)
DEALLOCATE (ZSP2VAR_epsilon)

IF (LHOOK) CALL DR_HOOK('SUJBVARENS',1,ZHOOK_HANDLE)

END SUBROUTINE SUJBVARENS
