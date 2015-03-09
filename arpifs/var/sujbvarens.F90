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
!      Modified   11-01-06 L.Berre    - cleaning (eg IPTJBPS and N_BGMEMBERS)
!     ------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK
USE YOMCST,   ONLY : RPI
USE YOMCT0,   ONLY : LECMWF
USE YOMLAP,   ONLY : YRLAP
USE YOMLUN,   ONLY : NULOUT   
USE YOMDIM,   ONLY : YRDIM
USE YOMDIMV,  ONLY : YRDIMV
USE YOMDIMF,  ONLY : YRDIMF
USE YOMVERT,  ONLY : YRVAB
USE YOMGEM,   ONLY : YRGEM
USE YOMGRIB,  ONLY : NGRBVO, NGRBT
USE YOMJG,    ONLY : JB_STRUCT
USE YOMMP0,   ONLY : MYPROC
USE YOMMP,    ONLY : YRMP
USE YOM_GRIB_CODES, ONLY : NGRBUCTP, NGRBUCLN, NGRBUCDV
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=)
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

#include "dir_trans.h"
#include "inv_trans.h"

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
ASSOCIATE(NPROMA=>YRDIM%NPROMA, NRESOL=>YRDIM%NRESOL, NSMAX=>YRDIM%NSMAX, &
 & NSPEC2=>YRDIM%NSPEC2, NUMP=>YRDIM%NUMP, &
 & NS2D=>YRDIMF%NS2D, NS3D=>YRDIMF%NS3D, &
 & NFLEVG=>YRDIMV%NFLEVG, NFLEVL=>YRDIMV%NFLEVL, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & MYMS=>YRLAP%MYMS, NASM0=>YRLAP%NASM0, &
 & NBSETLEV=>YRMP%NBSETLEV, NBSETSP=>YRMP%NBSETSP, NPSP=>YRMP%NPSP)

!     ------------------------------------------------------------------

9990 FORMAT ('ALLOCATED MEMORY FOR FORECAST DIFFERENCES',8(1X,I8))

!       Allocate memory to store the vectors

ALLOCATE (ZSP3MEM_epsilon(NFLEVL,NSPEC2,NS3D,JB_STRUCT%WJBCONF%N_BGMEMBERS))
ALLOCATE (ZSP2MEM_epsilon(NSPEC2,NS2D,JB_STRUCT%WJBCONF%N_BGMEMBERS))

ALLOCATE (ZSP3MEAN(NFLEVL,NSPEC2,NS3D))
ALLOCATE (ZSP2MEAN(NSPEC2,NS2D))

IGPBLKS=(NGPTOT-1)/NPROMA+1

ALLOCATE(ZSP2MEMR_epsilon(NS2D,NSPEC2,JB_STRUCT%WJBCONF%N_BGMEMBERS))

ALLOCATE(ZGP3MEM_epsilon(NPROMA,NFLEVL,NS3D,IGPBLKS,JB_STRUCT%WJBCONF%N_BGMEMBERS))
ALLOCATE(ZGP2MEM_epsilon(NPROMA,NS2D,IGPBLKS,JB_STRUCT%WJBCONF%N_BGMEMBERS))

ALLOCATE(ZGP3VAR_epsilon(NPROMA,NFLEVL,NS3D,IGPBLKS))
ALLOCATE(ZGP2VAR_epsilon(NPROMA,NS2D,IGPBLKS))

ALLOCATE(ZSP3VAR_epsilon(NFLEVL,NSPEC2,NS3D))
ALLOCATE(ZSP2VAR_epsilon(NS2D,NSPEC2))

IPTJBPS = HUGE(IPTJBPS)
IPTJBVO = HUGE(IPTJBVO)
IPTJBT  = HUGE(IPTJBT)

DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
  IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
    IPTJBPS = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
  ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBVO) THEN
    IPTJBVO = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
  ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBT) THEN
    IPTJBT  = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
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

JB_STRUCT%JB_DATA%SPJB = 0.0_JPRB
! ZPA2JB is always allocated while JB_STRUCT%JB_DATA%SPJB%SP2D is only present
! on procs that have surface pressure. It would be cleaner to
! do 2D work only on these procs... YT
!ZPA2JB(:,:) = 0.0_JPRB

ZSP3MEAN(:,:,:) = 0.0_JPRB
ZSP2MEAN(:,:) = 0.0_JPRB

jdate=1

DO jmember=1,JB_STRUCT%WJBCONF%N_BGMEMBERS

        !   read a background state

  clfile = JB_STRUCT%WJBCONF%CINBGSTATES
  WRITE (clfile(7:16),'(''m'',I3.3,''_d'',I3.3,'' '')') jmember,jdate
 
  WRITE (NULOUT,*) 'reading member ',jmember,' from file ',clfile
  
  CALL READVEC(clfile)
  
  !   save current background state
  !   and calculate ensemble mean

  ZSP3MEM_epsilon(:,:,:,jmember) = JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:)
  IF (NPSP==1) ZSP2MEM_epsilon(:,:,jmember)   = JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)
  ZSP3MEAN(:,:,:) = ZSP3MEAN(:,:,:) + &
&            ZSP3MEM_epsilon(:,:,:,jmember)/REAL(JB_STRUCT%WJBCONF%N_BGMEMBERS,JPRB)
  ZSP2MEAN(:,IPTJBPS) = ZSP2MEAN(:,IPTJBPS) + &
&                ZSP2MEM_epsilon(:,IPTJBPS,jmember)/REAL(JB_STRUCT%WJBCONF%N_BGMEMBERS,JPRB)

ENDDO

! Calculate differences to the mean

DO jmember=1,JB_STRUCT%WJBCONF%N_BGMEMBERS
  ZSP3MEM_epsilon(:,:,:,jmember) = &
& ZSP3MEM_epsilon(:,:,:,jmember) - ZSP3MEAN(:,:,:)
  ZSP2MEM_epsilon(:,IPTJBPS,jmember) = &
& ZSP2MEM_epsilon(:,IPTJBPS,jmember) - ZSP2MEAN(:,IPTJBPS)

! to avoid aliasing pad with 0

  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    DO JIR=0,MIN(1,IM)
      DO JN=IM,NSMAX
        INM  = NASM0(IM)+(JN-IM)*2+JIR  
        IF (JN>JB_STRUCT%CONFIG%NSMAXT) THEN
          ZSP3MEM_epsilon(1:NFLEVL,INM,1:NS3D,jmember)=0.0_JPRB
          ZSP2MEM_epsilon(INM,1:NS2D,jmember)=0.0_JPRB
        ENDIF
      ENDDO
    ENDDO
  ENDDO

  JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:) = ZSP3MEM_epsilon(:,:,:,jmember)
  IF (NPSP==1) JB_STRUCT%JB_DATA%SPJB%SP2D(:,:) = ZSP2MEM_epsilon(:,:,jmember)
  
  !   Apply the TL balance operator

  IF (.NOT.JB_STRUCT%CONFIG%LJB_UNIVARIATE) THEN
    IF (JB_STRUCT%CONFIG%LJB_OMEGA_BALANCE) THEN
      ALLOCATE (ZDIV(NFLEVL,NSPEC2))
      IF (.NOT.(ASSOCIATED(JB_STRUCT%JB_DATA%SPJB%VOR).AND. &
          &     ASSOCIATED(JB_STRUCT%JB_DATA%SPJB%T).AND. &
          &     ASSOCIATED(JB_STRUCT%JB_DATA%SPJB%DIV)     ) ) THEN
        CALL ABOR1('SUJBVARENS: JB_STRUCT%CONFIG%LJB_OMEGA_BALANCE REQUIRES VOR, T AND DIV IN JB')
      ENDIF
      CALL BALOMEGATL (YRLAP,JB_STRUCT%JB_DATA%SPJB%VOR, &
                     & JB_STRUCT%JB_DATA%SPJB%T,ZSP3MEAN(:,:,IPTJBVO), &
                     & ZSP3MEAN(:,:,IPTJBT),ZDIV)
      JB_STRUCT%JB_DATA%SPJB%DIV(:,:) = &
                   & JB_STRUCT%JB_DATA%SPJB%DIV(:,:) - ZDIV(:,:)
      DEALLOCATE (ZDIV)
    ENDIF
 
    ALLOCATE (ZZP(NFLEVG,NSPEC2))
    IF (JB_STRUCT%CONFIG%LJB_NONLINEAR_BALANCE) THEN
      IF (.NOT.(ASSOCIATED(JB_STRUCT%JB_DATA%SPJB%VOR))) THEN
        CALL ABOR1('SUJBVARENS: BALNONLINTL REQUIRES VORTICITY IN JB')
      ENDIF
      CALL BALNONLINTL(YRLAP,JB_STRUCT%JB_DATA%SPJB%VOR,ZSP3MEAN(:,:,IPTJBVO),ZZP)
    ELSE
      IF (.NOT.(ASSOCIATED(JB_STRUCT%JB_DATA%SPJB%VOR).AND. &
          &     ASSOCIATED(JB_STRUCT%JB_DATA%SPJB%DIV))) THEN
        CALL ABOR1('SUJBVARENS: BALSTAT REQUIRES VOR AND DIV IN JB')
      ENDIF
      CALL BALSTAT (NFLEVL,NSMAX,MYMS,NASM0,NSPEC2,JB_STRUCT%JB_DATA%SPJB%VOR, &
                  & JB_STRUCT%JB_DATA%SPJB%DIV, &
                  & ZZP,JB_STRUCT%JB_DATA%BFACT1,JB_STRUCT%JB_DATA%BFACT2)
    ENDIF
 
    IF (.NOT.ASSOCIATED(JB_STRUCT%JB_DATA%SPJB%T).OR. &
           & (NPSP==1.AND..NOT.ASSOCIATED(JB_STRUCT%JB_DATA%SPJB%SP))) THEN
      CALL ABOR1('SUJBVARENS: BALVERTI REQUIRES T AND LNSP IN JB')
    ENDIF
    CALL BALVERTI (YRLAP,ZZP,JB_STRUCT%JB_DATA%SPJB)
  
    DEALLOCATE (ZZP)
  ENDIF

  ZSP3MEM_epsilon(:,:,:,jmember) = JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:)
  IF (NPSP==1) ZSP2MEM_epsilon(:,:,jmember) = JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)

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

DO jmember=1,JB_STRUCT%WJBCONF%N_BGMEMBERS
  DO j2=1,NSPEC2
    ZSP2MEMR_epsilon(IPTJBPS,j2,jmember)=ZSP2MEM_epsilon(j2,IPTJBPS,jmember)
  ENDDO
  CALL INV_TRANS (PSPSC3A=ZSP3MEM_epsilon(:,:,:,jmember), &
                & PSPSC2=ZSP2MEMR_epsilon(:,:,jmember),&
                & KRESOL=NRESOL,KPROMA=NPROMA,KVSETSC3A=NBSETLEV,KVSETSC2=IVSETSC2, &
                & PGP3A=ZGP3MEM_epsilon(:,:,:,:,jmember),&
                & PGP2=ZGP2MEM_epsilon(:,:,:,jmember))
ENDDO

DEALLOCATE (ZSP3MEM_epsilon)
DEALLOCATE (ZSP2MEM_epsilon)
DEALLOCATE (ZSP2MEMR_epsilon)
 
! Calculate gridpoint variances

DO jmember=1,JB_STRUCT%WJBCONF%N_BGMEMBERS
  ZGP3VAR_epsilon(:,:,:,:)=ZGP3VAR_epsilon(:,:,:,:)+&
& ZGP3MEM_epsilon(:,:,:,:,jmember)*ZGP3MEM_epsilon(:,:,:,:,jmember)
  ZGP2VAR_epsilon(:,:,:)=ZGP2VAR_epsilon(:,:,:)+&
& ZGP2MEM_epsilon(:,:,:,jmember)*ZGP2MEM_epsilon(:,:,:,jmember)
ENDDO

DEALLOCATE (ZGP3MEM_epsilon)
DEALLOCATE (ZGP2MEM_epsilon)

ZGP3VAR_epsilon(:,:,:,:)= &
       & ZGP3VAR_epsilon(:,:,:,:)/REAL(JB_STRUCT%WJBCONF%N_BGMEMBERS-1,JPRB)
ZGP2VAR_epsilon(:,:,:)= &
       & ZGP2VAR_epsilon(:,:,:)/REAL(JB_STRUCT%WJBCONF%N_BGMEMBERS-1,JPRB)

! Transform gridpoint variances to spectral space

ZSP3VAR_epsilon=0.0_JPRB
ZSP2VAR_epsilon=0.0_JPRB

 CALL DIR_TRANS (PSPSC3A=ZSP3VAR_epsilon(:,:,:),PSPSC2=ZSP2VAR_epsilon(:,:),&
               & KRESOL=NRESOL,KPROMA=NPROMA,KVSETSC3A=NBSETLEV,KVSETSC2=IVSETSC2, &
               & PGP3A=ZGP3VAR_epsilon(:,:,:,:),&
               & PGP2=ZGP2VAR_epsilon(:,:,:))

DEALLOCATE (ZGP3VAR_epsilon)
DEALLOCATE (ZGP2VAR_epsilon)

DEALLOCATE (IVSETSC2)

! ---------------------------------------------------
! Filter the raw ensemble variances in spectral space
! ---------------------------------------------------
  
IF (JB_STRUCT%CONFIG%LFLTBGVARENS) THEN

  ALLOCATE(ZFILT(0:NSMAX))
  ALLOCATE(ITRUNC(JB_STRUCT%CONFIG%NFLEVTR,NS3D))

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

  IF (JB_STRUCT%CONFIG%NFLEVTR /= NFLEVL) THEN
    ALLOCATE(ITRUNC_MODEL(NFLEVL,NS3D))
    ALLOCATE(ZPSTD(NFLEVL))

    ITRUNC_MODEL=42_JPIM
    ZPSTD=0.0_JPRB

    DO JLEV=1,NFLEVL
      ZPSTD(JLEV)=YRVAB%VAH(JLEV)+YRVAB%VBH(JLEV)*ZPREF
    ENDDO
    
    clfile='std_pressure_L60'
    ALLOCATE(ZPS(JB_STRUCT%CONFIG%NFLEVTR))
    IF (MYPROC==IOMASTER .OR. .NOT.LECMWF) THEN
      OPEN(UNIT=60,FILE=TRIM(clfile),FORM='FORMATTED',ACCESS='SEQUENTIAL', &
         & STATUS='OLD')
      DO j=1,JB_STRUCT%CONFIG%NFLEVTR
        READ(60,*)ZPS(j)
      ENDDO
      CLOSE(60)
    ENDIF
  
    ALLOCATE(ZPSSOURCE(JB_STRUCT%CONFIG%NFLEVTR,NS3D))
    DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
      IPTJB = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
      IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA3 .OR. &
        & JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPGFL) THEN
        ZPSSOURCE(:,IPTJB)=ZPS
      ENDIF
    ENDDO
    DEALLOCATE(ZPS)

    ALLOCATE(ZTRUNC_MODEL(NFLEVL,NS3D))
    CALL INTAVG(ZPSSOURCE,REAL(ITRUNC,JPRB),JB_STRUCT%CONFIG%NFLEVTR, &
         &      JB_STRUCT%CONFIG%NFLEVTR,NS3D,NFLEVL,ZPSTD,ZTRUNC_MODEL)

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
  
  DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
    
    IPTJB = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
    IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
          DO JIR=0,MIN(1,IM)
            DO JN=IM,NSMAX
              INM  = NASM0(IM)+(JN-IM)*2+JIR  
              IF (JN<(JB_STRUCT%CONFIG%NSMAXT+1)) THEN
                ZFILT(JN)=COS(0.5_JPRB*RPI*REAL(MIN(JN,ITRUNC_PS),JPRB)/ &
                         & REAL(ITRUNC_PS,JPRB))**2 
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
              ZFILT(JN)=COS(0.5_JPRB*RPI* &
                     &  REAL(MIN(JN,ITRUNC_MODEL(JLEV,IPTJB)),JPRB)/ &
                     &  REAL(ITRUNC_MODEL(JLEV,IPTJB),JPRB))**2 
              INM  = NASM0(IM)+(JN-IM)*2+JIR  
              IF (JN<(JB_STRUCT%CONFIG%NSMAXT+1)) THEN
                ZSP3VAR_epsilon(JLEV,INM,IPTJB)=ZFILT(JN)* &
              & ZSP3VAR_epsilon(JLEV,INM,IPTJB)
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

  CALL WRITESTD(ZSP3VAR_epsilon(:,:,:),ZSP2VAR_epsilon(:,:), &
              & NGRBUCDV,NGRBUCTP,NGRBUCLN,clfile)
    
ENDIF

DEALLOCATE (ZSP3VAR_epsilon)
DEALLOCATE (ZSP2VAR_epsilon)

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUJBVARENS',1,ZHOOK_HANDLE)
END SUBROUTINE SUJBVARENS
