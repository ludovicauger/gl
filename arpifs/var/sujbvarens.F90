SUBROUTINE SUJBVARENS
!DEC$ NOOPTIMIZE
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
!      Modified   25-02-14 Y. Michel and B. Menetrier 
!                - Criterion with Non-Gaussian case, on the fly computations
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
USE YOMVAR,   ONLY : LWRISIGB
USE YOMGRIB,  ONLY : NGRBVO, NGRBT
USE YOMJG,    ONLY : JB_STRUCT
USE YOMMP0,   ONLY : MYPROC
USE YOMMP,    ONLY : YRMP
USE YOM_GRIB_CODES, ONLY : NGRBUCTP, NGRBUCLN, NGRBUCDV
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=)

!     ------------------------------------------------------------------
 
IMPLICIT NONE

INTEGER(KIND=JPIM),PARAMETER :: IOMASTER=1

INTEGER(KIND=JPIM) :: INMEMBERS
INTEGER(KIND=JPIM) :: j, j2, JFIELD, JLEV, INM, IG, IM, JN, JFIE, &
     & IPTJB, IMEMBER, jdate, IGPBLKS, JMLOC, JIR, IPTJBVO, IPTJBT,&
     & IPTJBPS, ITRUNC_PS

INTEGER(KIND=JPIM),ALLOCATABLE :: ITRUNC(:,:),ITRUNC_MODEL(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: IVSETSC2(:)

REAL(KIND=JPRB),ALLOCATABLE :: ZZP(:,:), ZDIV(:,:),&
       & ZSP3VAR(:,:,:), ZSP2VAR(:,:),&
       & ZSP2MEM(:,:,:), ZSP2MEMR(:,:,:), ZSP3MEM(:,:,:,:),&
       & ZSP3MEAN(:,:,:), ZSP2MEAN(:,:), &
       & ZSP3(:,:,:), ZSP2(:,:), ZSP2R(:,:), &
       & ZGP3(:,:,:,:), ZGP2(:,:,:), &
       & ZGP3MEAN(:,:,:,:), ZGP2MEAN(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZGP3VAR(:,:,:,:), ZGP2VAR(:,:,:),&
       & ZGP3MEM(:,:,:,:,:), ZGP2MEM(:,:,:,:), &
       & ZGP3M3(:,:,:,:), ZGP2M3(:,:,:), &
       & ZGP3M4(:,:,:,:), ZGP2M4(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZTRUNC_MODEL(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZPS(:),ZPSTD(:),ZPSSOURCE(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZFILT(:)

REAL(KIND=JPRB) :: ZPREF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

CHARACTER (LEN = 16) ::  CLFILE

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
#include "fltbgcalc_crt.intfb.h"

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
!* Simple alias
INMEMBERS=JB_STRUCT%WJBCONF%N_BGMEMBERS
IGPBLKS=(NGPTOT-1)/NPROMA+1

!       Allocate memory to store the vectors
IF(JB_STRUCT%CONFIG%LFLTBGVARENS_STORE) THEN
   ALLOCATE(ZSP3MEM(NFLEVL,NSPEC2,NS3D,INMEMBERS))
   ALLOCATE(ZSP2MEM(NSPEC2,NS2D,INMEMBERS))
   ALLOCATE(ZGP3MEM(NPROMA,NFLEVL,NS3D,IGPBLKS,INMEMBERS))
   ALLOCATE(ZGP2MEM(NPROMA,NS2D,IGPBLKS,INMEMBERS))
   ALLOCATE(ZSP2MEMR(NS2D,NSPEC2,INMEMBERS))
ELSE
   ALLOCATE(ZSP3(NFLEVL,NSPEC2,NS3D))
   ALLOCATE(ZSP2(NSPEC2,NS2D))
   ALLOCATE(ZGP3(NPROMA,NFLEVL,NS3D,IGPBLKS))
   ALLOCATE(ZGP2(NPROMA,NS2D,IGPBLKS))
   ALLOCATE(ZGP3MEAN(NPROMA,NFLEVL,NS3D,IGPBLKS))
   ALLOCATE(ZGP2MEAN(NPROMA,NS2D,IGPBLKS))
   ALLOCATE(ZSP2R(NS2D,NSPEC2))
ENDIF

ALLOCATE(ZSP3MEAN(NFLEVL,NSPEC2,NS3D))
ALLOCATE(ZSP3VAR(NFLEVL,NSPEC2,NS3D))

ALLOCATE(ZGP3VAR(NPROMA,NFLEVL,NS3D,IGPBLKS))
ALLOCATE(ZGP3M3(NPROMA,NFLEVL,NS3D,IGPBLKS))
ALLOCATE(ZGP3M4(NPROMA,NFLEVL,NS3D,IGPBLKS))

ALLOCATE(ZSP2MEAN(NSPEC2,NS2D))
ALLOCATE(ZSP2VAR(NS2D,NSPEC2))

ALLOCATE(ZGP2VAR(NPROMA,NS2D,IGPBLKS))
ALLOCATE(ZGP2M3(NPROMA,NS2D,IGPBLKS))
ALLOCATE(ZGP2M4(NPROMA,NS2D,IGPBLKS))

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

!     Calculate IVSETSC (The distribution over B-sets)
ALLOCATE (IVSETSC2(NS2D))
IG=0
DO JFIE=1,NS2D
   IVSETSC2(IG+1) = NBSETSP
   IG=IG+1
ENDDO

!       Calculate the background perturbations
WRITE (NULOUT,*) 'Calculating background differences and the mean background difference'
IF(JB_STRUCT%CONFIG%LFLTBGVARENS_STORE) THEN
   ZSP3MEM(:,:,:,:) = 0.0_JPRB
   ZSP2MEM(:,:,:) = 0.0_JPRB
ENDIF

JB_STRUCT%JB_DATA%SPJB = 0.0_JPRB
! ZPA2JB is always allocated while JB_STRUCT%JB_DATA%SPJB%SP2D is only present
! on procs that have surface pressure. It would be cleaner to
! do 2D work only on these procs... YT
!ZPA2JB(:,:) = 0.0_JPRB

ZSP3MEAN(:,:,:) = 0.0_JPRB
ZSP2MEAN(:,:) = 0.0_JPRB

jdate=1

DO IMEMBER=1,INMEMBERS
   !   read a background state
   CLFILE = JB_STRUCT%WJBCONF%CINBGSTATES
   WRITE (CLFILE(7:16),'(''m'',I3.3,''_d'',I3.3,'' '')') IMEMBER,jdate
   WRITE (NULOUT,*) 'reading member ',IMEMBER,' from file ',CLFILE
   CALL READVEC(CLFILE)

   !   save current background state
   !   and calculate ensemble mean
   IF(JB_STRUCT%CONFIG%LFLTBGVARENS_STORE) THEN
      ZSP3MEM(:,:,:,IMEMBER) = JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:)
      IF (NPSP==1) ZSP2MEM(:,:,IMEMBER)   = JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)
      ZSP3MEAN(:,:,:) = ZSP3MEAN(:,:,:) + &
           &            ZSP3MEM(:,:,:,IMEMBER)/REAL(INMEMBERS,JPRB)
      ZSP2MEAN(:,IPTJBPS) = ZSP2MEAN(:,IPTJBPS) + &
           &                ZSP2MEM(:,IPTJBPS,IMEMBER)/REAL(INMEMBERS,JPRB)
   ELSE
      ZSP3 = JB_STRUCT%JB_DATA%SPJB%SP3D
      IF (NPSP==1) ZSP2   = JB_STRUCT%JB_DATA%SPJB%SP2D
      ZSP3MEAN = ZSP3MEAN + ZSP3/REAL(INMEMBERS,JPRB)
      ZSP2MEAN(:,IPTJBPS) = ZSP2MEAN(:,IPTJBPS) + ZSP2(:,IPTJBPS)/REAL(INMEMBERS,JPRB)
   ENDIF
ENDDO

ZGP3MEAN=0.0_JPRB
ZGP2MEAN=0.0_JPRB
ZGP3VAR=0.0_JPRB
ZGP2VAR=0.0_JPRB
ZGP3M3=0.0_JPRB
ZGP2M3=0.0_JPRB
ZGP3M4=0.0_JPRB
ZGP2M4=0.0_JPRB
  
DO IMEMBER=1,INMEMBERS
   IF(JB_STRUCT%CONFIG%LFLTBGVARENS_STORE) THEN
      ! Calculate differences to the mean
      ZSP3MEM(:,:,:,IMEMBER) = &
           & ZSP3MEM(:,:,:,IMEMBER) - ZSP3MEAN(:,:,:)
      ZSP2MEM(:,IPTJBPS,IMEMBER) = &
           & ZSP2MEM(:,IPTJBPS,IMEMBER) - ZSP2MEAN(:,IPTJBPS)
      ! to avoid aliasing pad with 0
      DO JMLOC=1,NUMP
         IM=YRLAP%MYMS(JMLOC)
         DO JIR=0,MIN(1,IM)
            DO JN=IM,NSMAX
               INM  = YRLAP%NASM0(IM)+(JN-IM)*2+JIR  
               IF (JN>JB_STRUCT%CONFIG%NSMAXT) THEN
                  ZSP3MEM(1:NFLEVL,INM,1:NS3D,IMEMBER)=0.0_JPRB
                  ZSP2MEM(INM,1:NS2D,IMEMBER)=0.0_JPRB
               ENDIF
            ENDDO
         ENDDO
      ENDDO
      JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:) = ZSP3MEM(:,:,:,IMEMBER)
      IF (NPSP==1) JB_STRUCT%JB_DATA%SPJB%SP2D(:,:) = ZSP2MEM(:,:,IMEMBER)
   ELSE
      !   read a background state
      CLFILE = JB_STRUCT%WJBCONF%CINBGSTATES
      WRITE (CLFILE(7:16),'(''m'',I3.3,''_d'',I3.3,'' '')') IMEMBER,jdate
      WRITE (NULOUT,*) 'reading member ',IMEMBER,' from file ',CLFILE
      CALL READVEC(CLFILE)
      ZSP3 = JB_STRUCT%JB_DATA%SPJB%SP3D
      IF (NPSP==1) ZSP2   = JB_STRUCT%JB_DATA%SPJB%SP2D
      ! to avoid aliasing pad with 0
      DO JMLOC=1,NUMP
         IM=YRLAP%MYMS(JMLOC)
         DO JIR=0,MIN(1,IM)
            DO JN=IM,NSMAX
               INM  = YRLAP%NASM0(IM)+(JN-IM)*2+JIR  
               IF (JN>JB_STRUCT%CONFIG%NSMAXT) THEN
                  ZSP3(1:NFLEVL,INM,1:NS3D)=0.0_JPRB
                  ZSP2(INM,1:NS2D)=0.0_JPRB
               ENDIF
            ENDDO
         ENDDO
      ENDDO
      JB_STRUCT%JB_DATA%SPJB%SP3D = ZSP3
      IF (NPSP==1) JB_STRUCT%JB_DATA%SPJB%SP2D = ZSP2
   ENDIF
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
   IF(JB_STRUCT%CONFIG%LFLTBGVARENS_STORE) THEN
      ZSP3MEM(:,:,:,IMEMBER) = JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:)
      IF (NPSP==1) ZSP2MEM(:,:,IMEMBER) = JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)
   ELSE
      ZSP3 = JB_STRUCT%JB_DATA%SPJB%SP3D
      IF (NPSP==1) ZSP2 = JB_STRUCT%JB_DATA%SPJB%SP2D
      ! Transform bkg members from spectral to gridpoint space
      DO j2=1,NSPEC2
         ZSP2R(IPTJBPS,j2)=ZSP2(j2,IPTJBPS)
      ENDDO
      CALL INV_TRANS (PSPSC3A=ZSP3, &
           & PSPSC2=ZSP2R,&
           & KPROMA=NPROMA,KVSETSC3A=NBSETLEV,KVSETSC2=IVSETSC2, &
           & PGP3A=ZGP3,&
           & PGP2=ZGP2)
      ! Variance calculation
      IF(IMEMBER>1) THEN
         !* Fourth order
         ZGP3M4=ZGP3M4-4.0/REAL(IMEMBER,JPRB)*(ZGP3-ZGP3MEAN)*ZGP3M3 &
                    & +6.0/REAL(IMEMBER**2,JPRB)*(ZGP3-ZGP3MEAN)**2*ZGP3VAR &
                    & +REAL((IMEMBER-1)*(IMEMBER**2-3*IMEMBER+3),JPRB)/REAL(IMEMBER**3,JPRB)*(ZGP3-ZGP3MEAN)**4
         ZGP2M4=ZGP2M4-4.0/REAL(IMEMBER,JPRB)*(ZGP2-ZGP2MEAN)*ZGP2M3 &
                    & +6.0/REAL(IMEMBER**2,JPRB)*(ZGP2-ZGP2MEAN)**2*ZGP2VAR &
                    & +REAL((IMEMBER-1)*(IMEMBER**2-3*IMEMBER+3),JPRB)/REAL(IMEMBER**3,JPRB)*(ZGP2-ZGP2MEAN)**4
         !* Third order
         ZGP3M3=ZGP3M3-3.0/REAL(IMEMBER,JPRB)*(ZGP3-ZGP3MEAN)*ZGP3VAR &
                    & +REAL((IMEMBER-1)*(IMEMBER-2),JPRB)/REAL(IMEMBER**2,JPRB)*(ZGP3-ZGP3MEAN)**3
         ZGP2M3=ZGP2M3-3.0/REAL(IMEMBER,JPRB)*(ZGP2-ZGP2MEAN)*ZGP2VAR &
                 & +REAL((IMEMBER-1)*(IMEMBER-2),JPRB)/REAL(IMEMBER**2,JPRB)*(ZGP2-ZGP2MEAN)**3
         !* Second order
         ZGP3VAR=ZGP3VAR+REAL(IMEMBER-1,JPRB)/REAL(IMEMBER,JPRB)*((ZGP3-ZGP3MEAN)*(ZGP3-ZGP3MEAN))
         IF(NPSP==1) ZGP2VAR=ZGP2VAR+REAL(IMEMBER-1,JPRB)/REAL(IMEMBER,JPRB)*((ZGP2-ZGP2MEAN)*(ZGP2-ZGP2MEAN))
      ENDIF
      !* Mean updating
      ZGP3MEAN=ZGP3MEAN+(ZGP3-ZGP3MEAN)/REAL(IMEMBER,JPRB)
      IF(NPSP==1) ZGP2MEAN=ZGP2MEAN+(ZGP2-ZGP2MEAN)/REAL(IMEMBER,JPRB)
   ENDIF
ENDDO

DEALLOCATE (ZSP3MEAN)
DEALLOCATE (ZSP2MEAN)

IF(JB_STRUCT%CONFIG%LFLTBGVARENS_STORE) THEN
   ZSP2MEMR=0.0_JPRB
   ZGP3MEM=0.0_JPRB
   ZGP2MEM=0.0_JPRB
   ZGP3VAR=0.0_JPRB
   ZGP2VAR=0.0_JPRB
   ZGP3M4=0.0_JPRB
   ZGP2M4=0.0_JPRB
   ! Transform bkg members from spectral to gridpoint space
   DO IMEMBER=1,INMEMBERS
      DO j2=1,NSPEC2
         ZSP2MEMR(IPTJBPS,j2,IMEMBER)=ZSP2MEM(j2,IPTJBPS,IMEMBER)
      ENDDO
      CALL INV_TRANS (PSPSC3A=ZSP3MEM(:,:,:,IMEMBER), &
           & PSPSC2=ZSP2MEMR(:,:,IMEMBER),&
           & KRESOL=NRESOL,KPROMA=NPROMA,&
           & KVSETSC3A=NBSETLEV,KVSETSC2=IVSETSC2, &
           & PGP3A=ZGP3MEM(:,:,:,:,IMEMBER),&
           & PGP2=ZGP2MEM(:,:,:,IMEMBER))
   ENDDO
   DEALLOCATE (ZSP3MEM)
   DEALLOCATE (ZSP2MEM)
   DEALLOCATE (ZSP2MEMR)

   ! Calculate gridpoint variances
   DO IMEMBER=1,INMEMBERS
      ZGP3VAR(:,:,:,:)=ZGP3VAR(:,:,:,:)+&
           & ZGP3MEM(:,:,:,:,IMEMBER)*ZGP3MEM(:,:,:,:,IMEMBER)
      ZGP2VAR(:,:,:)=ZGP2VAR(:,:,:)+&
           & ZGP2MEM(:,:,:,IMEMBER)*ZGP2MEM(:,:,:,IMEMBER)
	   ZGP3M4(:,:,:,:)=ZGP3M4(:,:,:,:)+&
           & ZGP3MEM(:,:,:,:,IMEMBER)*ZGP3MEM(:,:,:,:,IMEMBER)*&
           & ZGP3MEM(:,:,:,:,IMEMBER)*ZGP3MEM(:,:,:,:,IMEMBER)
      ZGP2M4(:,:,:)=ZGP2M4(:,:,:)+&
           & ZGP2MEM(:,:,:,IMEMBER)*ZGP2MEM(:,:,:,IMEMBER)*&
           & ZGP2MEM(:,:,:,IMEMBER)*ZGP2MEM(:,:,:,IMEMBER)
   ENDDO
   DEALLOCATE (ZGP3MEM)
   DEALLOCATE (ZGP2MEM)
ENDIF

! Variances normalization
ZGP3VAR=ZGP3VAR/REAL(INMEMBERS-1,JPRB)
ZGP2VAR=ZGP2VAR/REAL(INMEMBERS-1,JPRB)
ZGP3M4=ZGP3M4/REAL(INMEMBERS,JPRB)
ZGP2M4=ZGP2M4/REAL(INMEMBERS,JPRB)
  
! Transform gridpoint variances to spectral space
ZSP3VAR=0.0_JPRB
ZSP2VAR=0.0_JPRB
CALL DIR_TRANS (PSPSC3A=ZSP3VAR(:,:,:),PSPSC2=ZSP2VAR(:,:),&
     & KRESOL=NRESOL,KPROMA=NPROMA, &
     & KVSETSC3A=NBSETLEV,KVSETSC2=IVSETSC2, &
     & PGP3A=ZGP3VAR(:,:,:,:),&
     & PGP2=ZGP2VAR(:,:,:))
DEALLOCATE (ZGP3VAR)
DEALLOCATE (ZGP2VAR)
DEALLOCATE (IVSETSC2)

! Write the raw std in a GRIB file (optional)
IF (LWRISIGB) THEN
   CLFILE='raw_std_ens'
   CALL WRITESTD(ZSP3VAR(:,:,:),ZSP2VAR(:,:),NGRBUCDV,NGRBUCTP,NGRBUCLN,CLFILE)
ENDIF

WRITE (NULOUT,*) 'Filter the raw ensemble variances in spectral space'

IF (JB_STRUCT%CONFIG%LFLTBGCALC_CRT) THEN

   ! Estimate filter truncations from BM's method and
   ! filter the raw ensemble variances at the same time
   CALL FLTBGCALC_CRT(ZSP2VAR,ZSP3VAR,ZGP2M4,ZGP3M4)

ELSEIF (JB_STRUCT%CONFIG%LFLTBGVARENS) THEN

   ! Filter the raw ensemble variances in spectral space
   ! Uses the objective truncations from an ascii file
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
   ZPREF=101325._JPRB

   IF (JB_STRUCT%CONFIG%NFLEVTR /= NFLEVL) THEN
      ALLOCATE(ITRUNC_MODEL(NFLEVL,NS3D))
      ALLOCATE(ZPSTD(NFLEVL))
      ITRUNC_MODEL=42_JPIM
      ZPSTD=0.0_JPRB
      DO JLEV=1,NFLEVL
         ZPSTD(JLEV)=YRVAB%VAH(JLEV)+YRVAB%VBH(JLEV)*ZPREF
      ENDDO
      
      CLFILE='std_pressure_L60'
      ALLOCATE(ZPS(JB_STRUCT%CONFIG%NFLEVTR))
      IF (MYPROC==IOMASTER .OR. .NOT.LECMWF) THEN
         OPEN(UNIT=60,FILE=TRIM(CLFILE),FORM='FORMATTED',ACCESS='SEQUENTIAL', &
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
                     ZSP2VAR(IPTJB,INM)=ZFILT(JN)*ZSP2VAR(IPTJB,INM)
                  ELSE
                     ZSP2VAR(IPTJB,INM)=0.0_JPRB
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
                        ZSP3VAR(JLEV,INM,IPTJB)=ZFILT(JN)* &
                             & ZSP3VAR(JLEV,INM,IPTJB)
                     ELSE
                        ZSP3VAR(JLEV,INM,IPTJB)=0.0_JPRB
                     ENDIF
                  ENDDO
               ENDDO
            ENDDO
         ENDDO
      ENDIF
   ENDDO
   DEALLOCATE(ZFILT)
   DEALLOCATE(ITRUNC_MODEL)
ENDIF

 ! Write the filtered std in a GRIB file
 CLFILE='filtered_std_ens'
 CALL WRITESTD(ZSP3VAR(:,:,:),ZSP2VAR(:,:),NGRBUCDV,NGRBUCTP,NGRBUCLN,CLFILE)

 DEALLOCATE (ZSP3VAR)
 DEALLOCATE (ZSP2VAR)
 
!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUJBVARENS',1,ZHOOK_HANDLE)
END SUBROUTINE SUJBVARENS
!     ------------------------------------------------------------------
