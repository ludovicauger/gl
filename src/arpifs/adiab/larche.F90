SUBROUTINE LARCHE(YDTCCO,YDTSCO,KPROMA,KSTART,KPROF,KFLEV,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI,&
 & PLOCEN,PMUCEN,YDGSGEOM,YDCSGEOM,&
 & PSCO,KROT,PCCO)  

!**** *LARCHE  -  semi-LAgrangian scheme:
!                 Research of the Coordinates (of the medium or origin point).

!     Purpose.
!     --------
!       Computes the longitude and latitude of the interpolation
!       point from its cartesian coordinates.
!       Then computes the vector displacement matrix
!                        I po pq I
!                        I       I
!                        I-pq po I
!       from the interpolation point to the grid point.

!**   Interface.
!     ----------
!        *CALL* *LARCHE(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA   - horizontal dimension.
!          KSTART   - first element of arrays where computations are performed.
!          KPROF    - depth of work.
!          KFLEV    - vertical dimension.
!          KSTTYP   - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET  - 2*c (where c is the stretching factor).
!          PC2M1    - c*c-1.
!          PC2P1    - c*c+1.
!          PI       - number PI
!          PDEPI    - 2 * PI
!          PLOCEN   - geographic longitude of the stretching pole.
!          PMUCEN   - sinus of the geographic latitude of the stretching pole.
!          YDGSGEOM - grid point geometry.
!          YDCSGEOM - computational sphere geometry.
!          PSCO     - information about geographic position of interpol. point.
!          KROT     - KROT=1: computation of the elements po and pq
!                     of the wind displacement matrix.
!                     KROT=0: no computation.

!        OUTPUT:
!          PCCO     - information about comput. space position of interpol. point.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD, after the subroutine LAGINT0 written by Maurice IMBARD
!        Alain CRAPLET and Michel ROCHAS  METEO FRANCE/EERM/CRMD

!     Modifications.
!     --------------
!        Original : FEBRUARY 1992.
!        J. HAGUE : JANUARY  2003.   MASS Vector Functions       
!        D.SALMOND : JUNE  2003.    Remove vdiv for adjoint test
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        K.Yessad : Aug 2005 : Cleaning
!        K. Yessad (Aug 2009): always use root (QX,QY) for (p,q) variables names
!        K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!        G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived types TGSGEOM and TCSGEOM
!        T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!        R. El Khatib 02-Sep-2014 Optimization :
!            N_VMASS < 0 used as an option where non-vectorizing ACOS and ASIN
!            are isolated in a specific loop
!     ------------------------------------------------------------------

USE PARKIND1    , ONLY : JPIM, JPRB
USE YOMHOOK     , ONLY : LHOOK, DR_HOOK
USE YOMCSGEOM   , ONLY : TCSGEOM
USE YOMGSGEOM   , ONLY : TGSGEOM
USE YOMJFH      , ONLY : N_VMASS
USE INTDYNSL_MOD, ONLY : TSCO,TCCO
USE LARCHE_HLP  , ONLY : JFH_VMOD, JFH_VIF2

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TCCO)        ,INTENT(IN)    :: YDTCCO
TYPE(TSCO)        ,INTENT(IN)    :: YDTSCO
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTTYP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDSTRET
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2M1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2P1
REAL(KIND=JPRB)   ,INTENT(IN)    :: PI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDEPI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLOCEN
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMUCEN
TYPE(TGSGEOM)     ,INTENT(IN)    :: YDGSGEOM
TYPE(TCSGEOM)     ,INTENT(IN)    :: YDCSGEOM
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSCO(KPROMA,KFLEV,YDTSCO%NDIM)
INTEGER(KIND=JPIM),INTENT(IN)    :: KROT 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCCO(KPROMA,KFLEV,YDTCCO%NDIM)

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZTMP1(KPROMA)
REAL(KIND=JPRB) :: ZTMP2(KPROMA)
REAL(KIND=JPRB) :: ZTMP4(KPROMA)
REAL(KIND=JPRB) :: ZTMP5(KPROMA)
REAL(KIND=JPRB) :: ZTMP6(KPROMA)
REAL(KIND=JPRB) :: ZTMP7(KPROMA)

INTEGER(KIND=JPIM) :: JLEV, JROF, ILEN

REAL(KIND=JPRB) :: Z1ST, Z1STT, ZCA, ZCOSCO, ZCOSL2, ZCOSLA,&
 & ZCOSLR, ZDECO, ZDI, ZEPS, ZFACT1, ZFACT2, ZMU, ZP, &
 & ZPCLAP, ZPCLOP, ZPSLAP, ZPSLOP, ZQ, ZSA, &
 & ZSINCO, ZSINLA, ZXX, ZYY, ZZP, ZZW, &
 & ZZX, ZZY, ZZZ  

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCHE',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF LAT LON OF THE INTERPOLATION POINT.
!              IF KROT=1 COMPUTATION OF THE WIND DISPLACEMENT MATRIX
!              FROM THE INTERPOLATION POINT TO THE FINAL POINT.
!              ( T FOR LATITUDE THETA, L FOR LONGITUDE LAMBDA).
!              PCCO(.,.,YDTCCO%M_RQX)= ( 1 / (1+cos(PHI)) )
!                  *( cos(TG)*cos(T) + (1+sin(TG)*sin(T))*cos(L-LG) )
!              PCCO(.,.,YDTCCO%M_RQY)= (-1 / (1+cos(PHI)) )
!                  *( sin(TG)+sin(T) ) * sin(L-LG)
!     ------------------------------------------------------------------

ZEPS=1.E-14_JPRB

IF(KSTTYP == 1) THEN

!        POLE STRETCHING, NO POLE TILTING.

  IF(N_VMASS == 0) THEN

!   ---- standard vector code

    DO JLEV=1,KFLEV
!DIR$ NOFUSION
!DIR$ PREFERVECTOR
      DO JROF=KSTART,KPROF
        ZCOSLR=SQRT(PSCO(JROF,JLEV,YDTSCO%M_COSCO)*PSCO(JROF,JLEV,YDTSCO%M_COSCO)&
         & +PSCO(JROF,JLEV,YDTSCO%M_SINCO)*PSCO(JROF,JLEV,YDTSCO%M_SINCO))  
        ZCOSLR=MAX(ZEPS,ZCOSLR)
        ZTMP7(JROF)=ZCOSLR
        ZFACT1 = 1.0_JPRB/(PC2P1-PC2M1*PSCO(JROF,JLEV,YDTSCO%M_SINLA))
        ZFACT2 = PDSTRET*ZFACT1
        ZCOSCO= PSCO(JROF,JLEV,YDTSCO%M_COSCO)*ZFACT2
        ZSINCO= PSCO(JROF,JLEV,YDTSCO%M_SINCO)*ZFACT2
        ZCOSLA= ZCOSLR*ZFACT2
        ZSINLA= (PC2P1*PSCO(JROF,JLEV,YDTSCO%M_SINLA)-PC2M1)*ZFACT1
        ZXX   = YDCSGEOM%RCOLON(JROF)*ZCOSCO-YDCSGEOM%RSILON(JROF)*ZSINCO
        ZYY   = YDCSGEOM%RSILON(JROF)*ZCOSCO+YDCSGEOM%RCOLON(JROF)*ZSINCO
        ZTMP5(JROF) = ZYY
        ZMU   = MAX(-1.0_JPRB,MIN(1.0_JPRB,ZSINLA))
        ZZW   = MAX(-1.0_JPRB,MIN(1.0_JPRB,ZXX/ZCOSLA))
        ZTMP6(JROF)= ZMU
        ZTMP4(JROF)= ZZW
      ENDDO
!DIR$ PREFERVECTOR
      DO JROF=KSTART,KPROF
        ZTMP6(JROF)=ASIN(ZTMP6(JROF))
        ZTMP4(JROF)=ACOS(ZTMP4(JROF))
      ENDDO
      DO JROF=KSTART,KPROF
        PCCO(JROF,JLEV,YDTCCO%M_RLAT)=ZTMP6(JROF)
        PCCO(JROF,JLEV,YDTCCO%M_RLON)=MOD(PI+SIGN(1.0_JPRB,ZTMP5(JROF))*(ZTMP4(JROF)-PI),PDEPI)
      ENDDO
      IF (KROT == 1) THEN
        DO JROF=KSTART,KPROF
          ZDECO =1.0_JPRB/(1.0_JPRB+PSCO(JROF,JLEV,YDTSCO%M_COPHI))
          Z1ST  =1.0_JPRB/ZTMP7(JROF)
          PCCO(JROF,JLEV,YDTCCO%M_RQX)=(YDGSGEOM%GSQM2(JROF)*ZTMP7(JROF)&
           & +(1.0_JPRB+YDGSGEOM%GEMU(JROF)*PSCO(JROF,JLEV,YDTSCO%M_SINLA))&
           & *PSCO(JROF,JLEV,YDTSCO%M_COSCO)*Z1ST )*ZDECO  
          PCCO(JROF,JLEV,YDTCCO%M_RQY)=-(YDGSGEOM%GEMU(JROF)+PSCO(JROF,JLEV,YDTSCO%M_SINLA))&
           & *(PSCO(JROF,JLEV,YDTSCO%M_SINCO)*Z1ST)*ZDECO  
        ENDDO
      ENDIF
    ENDDO

  ELSEIF(N_VMASS < 0) THEN

!   ---- isolate not-vectorizing ACOS and ASIN in a specific loop

    DO JLEV=1,KFLEV

      DO JROF=KSTART,KPROF
        ZCOSLR=SQRT(PSCO(JROF,JLEV,YDTSCO%M_COSCO)*PSCO(JROF,JLEV,YDTSCO%M_COSCO)&
         & +PSCO(JROF,JLEV,YDTSCO%M_SINCO)*PSCO(JROF,JLEV,YDTSCO%M_SINCO))  
        ZTMP5(JROF)=MAX(ZEPS,ZCOSLR)
        ZFACT1 = 1.0_JPRB/(PC2P1-PC2M1*PSCO(JROF,JLEV,YDTSCO%M_SINLA))
        ZFACT2 = PDSTRET*ZFACT1
        ZCOSCO= PSCO(JROF,JLEV,YDTSCO%M_COSCO)*ZFACT2
        ZSINCO= PSCO(JROF,JLEV,YDTSCO%M_SINCO)*ZFACT2
        ZCOSLA= ZTMP5(JROF)*ZFACT2
        ZSINLA= (PC2P1*PSCO(JROF,JLEV,YDTSCO%M_SINLA)-PC2M1)*ZFACT1
        ZXX   = YDCSGEOM%RCOLON(JROF)*ZCOSCO-YDCSGEOM%RSILON(JROF)*ZSINCO
        ZTMP4(JROF) = YDCSGEOM%RSILON(JROF)*ZCOSCO+YDCSGEOM%RCOLON(JROF)*ZSINCO
        ZTMP1(JROF) = MAX(-1.0_JPRB,MIN(1.0_JPRB,ZSINLA))
        ZTMP2(JROF) = MAX(-1.0_JPRB,MIN(1.0_JPRB,ZXX/ZCOSLA))
      ENDDO

      DO JROF=KSTART,KPROF
        PCCO(JROF,JLEV,YDTCCO%M_RLAT)=ASIN(ZTMP1(JROF))
        PCCO(JROF,JLEV,YDTCCO%M_RLON)=PI+SIGN(1.0_JPRB,ZTMP4(JROF))*(ACOS(ZTMP2(JROF))-PI)
      ENDDO
!     Even mod may not vectorize - let a chance for the compiler to fuse loops
      DO JROF=KSTART,KPROF
        PCCO(JROF,JLEV,YDTCCO%M_RLON)=MOD(PCCO(JROF,JLEV,YDTCCO%M_RLON),PDEPI)
      ENDDO

      IF (KROT == 1) THEN
        DO JROF=KSTART,KPROF
          ZDECO =1.0_JPRB/(1.0_JPRB+PSCO(JROF,JLEV,YDTSCO%M_COPHI))
          Z1ST  =1.0_JPRB/ZTMP5(JROF)
          PCCO(JROF,JLEV,YDTCCO%M_RQX)=(YDGSGEOM%GSQM2(JROF)*ZTMP5(JROF)&
           & +(1.0_JPRB+YDGSGEOM%GEMU(JROF)*PSCO(JROF,JLEV,YDTSCO%M_SINLA))&
           & *PSCO(JROF,JLEV,YDTSCO%M_COSCO)*Z1ST )*ZDECO  
          PCCO(JROF,JLEV,YDTCCO%M_RQY)=-(YDGSGEOM%GEMU(JROF)+PSCO(JROF,JLEV,YDTSCO%M_SINLA))&
           & *(PSCO(JROF,JLEV,YDTSCO%M_SINCO)*Z1ST)*ZDECO  
        ENDDO
      ENDIF

    ENDDO

  ELSE

!   ---- Using MASS library vector routines

    ILEN=KPROF-KSTART+1
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZTMP1(JROF-KSTART+1)=PC2P1-PC2M1*PSCO(JROF,JLEV,YDTSCO%M_SINLA)
      ENDDO

      CALL VREC(ZTMP2,ZTMP1,ILEN)

      DO JROF=KSTART,KPROF
        ZCOSLR=SQRT(PSCO(JROF,JLEV,YDTSCO%M_COSCO)*PSCO(JROF,JLEV,YDTSCO%M_COSCO)&
         & +PSCO(JROF,JLEV,YDTSCO%M_SINCO)*PSCO(JROF,JLEV,YDTSCO%M_SINCO))  
        ZCOSLR=MAX(ZEPS,ZCOSLR)
        ZFACT1= PDSTRET*ZTMP2(JROF-KSTART+1)
        ZCOSCO= PSCO(JROF,JLEV,YDTSCO%M_COSCO)*ZFACT1
        ZSINCO= PSCO(JROF,JLEV,YDTSCO%M_SINCO)*ZFACT1
        ZCOSLA= ZCOSLR*ZFACT1
        ZSINLA= (PC2P1*PSCO(JROF,JLEV,YDTSCO%M_SINLA)-PC2M1)*ZTMP2(JROF-KSTART+1)
        ZXX   = YDCSGEOM%RCOLON(JROF)*ZCOSCO-YDCSGEOM%RSILON(JROF)*ZSINCO
        ZYY   = YDCSGEOM%RSILON(JROF)*ZCOSCO+YDCSGEOM%RCOLON(JROF)*ZSINCO
        PCCO(JROF,JLEV,YDTCCO%M_RLON)=SIGN(1.0_JPRB,ZYY)
        ZTMP2(JROF-KSTART+1)   =ZSINLA 
        ZTMP7(JROF-KSTART+1)  = ZXX/ZCOSLA
! Note: replacing ZXX/ZCOSLA by vdiv not good for adjoint test
        IF(KROT == 1) THEN
          ZTMP4(JROF-KSTART+1) = 1.0_JPRB+PSCO(JROF,JLEV,YDTSCO%M_COPHI)
          ZTMP5(JROF-KSTART+1) = ZCOSLR
        ENDIF
      ENDDO

      CALL JFH_VIF2(ZTMP2,KPROF-KSTART+1)
      CALL VASIN(ZTMP6,ZTMP2,ILEN)
      CALL JFH_VIF2(ZTMP2,ILEN)
      CALL VASIN(PCCO(KSTART,JLEV,YDTCCO%M_RLAT),ZTMP2,ILEN)
      CALL JFH_VIF2(ZTMP7,ILEN)
      CALL VACOS(ZTMP1,ZTMP7,ILEN)

      DO JROF=KSTART,KPROF
        PCCO(JROF,JLEV,YDTCCO%M_RLON)=PI+PCCO(JROF,JLEV,YDTCCO%M_RLON)*(ZTMP1(JROF-KSTART+1)-PI)
      ENDDO

      CALL JFH_VMOD(PCCO(KSTART,JLEV,YDTCCO%M_RLON),PDEPI,KPROF-KSTART+1)

      IF (KROT == 1) THEN

        CALL VREC(ZTMP1,ZTMP4,ILEN)
        CALL VREC(ZTMP2,ZTMP5,ILEN)

        DO JROF=KSTART,KPROF
          ZCOSLR=ZTMP5(JROF-KSTART+1)
          ZDECO =ZTMP1(JROF-KSTART+1)
          Z1ST  =ZTMP2(JROF-KSTART+1)
          PCCO(JROF,JLEV,YDTCCO%M_RQX)=(YDGSGEOM%GSQM2(JROF)*ZCOSLR&
           & +(1.0_JPRB+YDGSGEOM%GEMU(JROF)*PSCO(JROF,JLEV,YDTSCO%M_SINLA))&
           & *PSCO(JROF,JLEV,YDTSCO%M_COSCO)*Z1ST )*ZDECO  
          PCCO(JROF,JLEV,YDTCCO%M_RQY)=-(YDGSGEOM%GEMU(JROF)+PSCO(JROF,JLEV,YDTSCO%M_SINLA))&
           & *(PSCO(JROF,JLEV,YDTSCO%M_SINCO)*Z1ST)*ZDECO  

        ENDDO
      ENDIF
    ENDDO
  ENDIF !End using MASS library vector routines

ELSEIF(KSTTYP == 2) THEN

!        POLE STRETCHING AND TILTING.

  ZPSLAP = PMUCEN
  ZPCLAP = SQRT(1.0_JPRB-PMUCEN*PMUCEN)
  ZPSLOP = SIN(PLOCEN)
  ZPCLOP = COS(PLOCEN)

  IF(N_VMASS == 0) THEN

!   ---- standard vector code

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF

      ZZY   = YDGSGEOM%GESLO(JROF)*PSCO(JROF,JLEV,YDTSCO%M_COSCO)+YDGSGEOM%GECLO(JROF)*PSCO(JROF,JLEV,YDTSCO%M_SINCO)
      ZZX   = YDGSGEOM%GECLO(JROF)*PSCO(JROF,JLEV,YDTSCO%M_COSCO)-YDGSGEOM%GESLO(JROF)*PSCO(JROF,JLEV,YDTSCO%M_SINCO)
      ZCOSL2= ZZY*ZZY+ZZX*ZZX
      ZCOSLR= SQRT(ZCOSL2)
      ZCOSLR= MAX(ZEPS,ZCOSLR)
      ZZZ   = ZZX*ZPCLOP+ZPSLOP*ZZY
      ZZP   = ZPSLAP*PSCO(JROF,JLEV,YDTSCO%M_SINLA)+ZPCLAP*ZZZ
      ZDI= 1.0_JPRB/(PC2P1-PC2M1*ZZP)
      ZYY   = PDSTRET*ZDI*(-ZPCLOP*ZZY+ZPSLOP*ZZX)
      ZXX   = PDSTRET*ZDI*(ZPCLAP*PSCO(JROF,JLEV,YDTSCO%M_SINLA)-ZPSLAP*ZZZ)
      ZCOSLA= SQRT(ZXX*ZXX+ZYY*ZYY)
      ZCOSLA= MAX(ZEPS,ZCOSLA)
      ZSINLA=-(PC2M1-PC2P1*ZZP)*ZDI
      ZMU   = MAX(-1.0_JPRB,MIN(1.0_JPRB,ZSINLA))
      ZZW   = MAX(-1.0_JPRB,MIN(1.0_JPRB,ZXX/ZCOSLA))

      PCCO(JROF,JLEV,YDTCCO%M_RLAT)=ASIN(ZMU)
      PCCO(JROF,JLEV,YDTCCO%M_RLON)=MOD(PI+SIGN(1.0_JPRB,ZYY)*(ACOS(ZZW)-PI),PDEPI)

      IF (KROT == 1) THEN

        ZDECO =1.0_JPRB/(1.0_JPRB+PSCO(JROF,JLEV,YDTSCO%M_COPHI))
        Z1ST  =1.0_JPRB/ZCOSLR
        Z1STT =Z1ST/ZCOSLA

        ZP = (YDGSGEOM%GSQM2(JROF)*ZCOSLR&
         & +(1.0_JPRB+YDGSGEOM%GEMU(JROF)*PSCO(JROF,JLEV,YDTSCO%M_SINLA))&
         & *PSCO(JROF,JLEV,YDTSCO%M_COSCO)*Z1ST )*ZDECO  
        ZQ =-(YDGSGEOM%GEMU(JROF)+PSCO(JROF,JLEV,YDTSCO%M_SINLA))*(PSCO(JROF,JLEV,YDTSCO%M_SINCO)*Z1ST )*ZDECO
        ZCA=PDSTRET*ZDI*(ZPSLAP*ZCOSL2-ZPCLAP*PSCO(JROF,JLEV,YDTSCO%M_SINLA)*ZZZ)*Z1STT
        ZSA=-ZYY*ZPCLAP*Z1STT
        PCCO(JROF,JLEV,YDTCCO%M_RQX)=ZP*ZCA+ZQ*ZSA
        PCCO(JROF,JLEV,YDTCCO%M_RQY)=ZQ*ZCA-ZP*ZSA

      ENDIF
    ENDDO
  ENDDO

  ELSEIF(N_VMASS < 0) THEN

!   ---- isolate not-vectorizing ACOS and ASIN in a specific loop

  DO JLEV=1,KFLEV

    DO JROF=KSTART,KPROF

      ZZY   = YDGSGEOM%GESLO(JROF)*PSCO(JROF,JLEV,YDTSCO%M_COSCO)+YDGSGEOM%GECLO(JROF)*PSCO(JROF,JLEV,YDTSCO%M_SINCO)
      ZZX   = YDGSGEOM%GECLO(JROF)*PSCO(JROF,JLEV,YDTSCO%M_COSCO)-YDGSGEOM%GESLO(JROF)*PSCO(JROF,JLEV,YDTSCO%M_SINCO)
      ZZZ   = ZZX*ZPCLOP+ZPSLOP*ZZY
      ZZP   = ZPSLAP*PSCO(JROF,JLEV,YDTSCO%M_SINLA)+ZPCLAP*ZZZ
      ZDI= 1.0_JPRB/(PC2P1-PC2M1*ZZP)
      ZYY   = PDSTRET*ZDI*(-ZPCLOP*ZZY+ZPSLOP*ZZX)
      ZXX   = PDSTRET*ZDI*(ZPCLAP*PSCO(JROF,JLEV,YDTSCO%M_SINLA)-ZPSLAP*ZZZ)
      ZCOSLA= SQRT(ZXX*ZXX+ZYY*ZYY)
      ZCOSLA= MAX(ZEPS,ZCOSLA)
      ZSINLA=-(PC2M1-PC2P1*ZZP)*ZDI
      ZTMP4(JROF)   = ZYY
      ZTMP1(JROF)   = MAX(-1.0_JPRB,MIN(1.0_JPRB,ZSINLA))
      ZTMP2(JROF)   = MAX(-1.0_JPRB,MIN(1.0_JPRB,ZXX/ZCOSLA))

    ENDDO

    DO JROF=KSTART,KPROF
      PCCO(JROF,JLEV,YDTCCO%M_RLAT)=ASIN(ZTMP1(JROF))
      PCCO(JROF,JLEV,YDTCCO%M_RLON)=PI+SIGN(1.0_JPRB,ZTMP4(JROF))*(ACOS(ZTMP2(JROF))-PI)
    ENDDO
!   Even mod may not vectorize - let a chance for the compiler to fuse loops
    DO JROF=KSTART,KPROF
      PCCO(JROF,JLEV,YDTCCO%M_RLON)=MOD(PCCO(JROF,JLEV,YDTCCO%M_RLON),PDEPI)
    ENDDO

    IF (KROT == 1) THEN
      DO JROF=KSTART,KPROF

      ZZY   = YDGSGEOM%GESLO(JROF)*PSCO(JROF,JLEV,YDTSCO%M_COSCO)+YDGSGEOM%GECLO(JROF)*PSCO(JROF,JLEV,YDTSCO%M_SINCO)
      ZZX   = YDGSGEOM%GECLO(JROF)*PSCO(JROF,JLEV,YDTSCO%M_COSCO)-YDGSGEOM%GESLO(JROF)*PSCO(JROF,JLEV,YDTSCO%M_SINCO)
      ZCOSL2= ZZY*ZZY+ZZX*ZZX
      ZCOSLR= SQRT(ZCOSL2)
      ZCOSLR= MAX(ZEPS,ZCOSLR)
      ZZZ   = ZZX*ZPCLOP+ZPSLOP*ZZY
      ZZP   = ZPSLAP*PSCO(JROF,JLEV,YDTSCO%M_SINLA)+ZPCLAP*ZZZ
      ZDI= 1.0_JPRB/(PC2P1-PC2M1*ZZP)
      ZYY   = PDSTRET*ZDI*(-ZPCLOP*ZZY+ZPSLOP*ZZX)
      ZXX   = PDSTRET*ZDI*(ZPCLAP*PSCO(JROF,JLEV,YDTSCO%M_SINLA)-ZPSLAP*ZZZ)
      ZCOSLA= SQRT(ZXX*ZXX+ZYY*ZYY)
      ZCOSLA= MAX(ZEPS,ZCOSLA)

      ZDECO =1.0_JPRB/(1.0_JPRB+PSCO(JROF,JLEV,YDTSCO%M_COPHI))
      Z1ST  =1.0_JPRB/ZCOSLR
      Z1STT =Z1ST/ZCOSLA

      ZP = (YDGSGEOM%GSQM2(JROF)*ZCOSLR&
       & +(1.0_JPRB+YDGSGEOM%GEMU(JROF)*PSCO(JROF,JLEV,YDTSCO%M_SINLA))&
       & *PSCO(JROF,JLEV,YDTSCO%M_COSCO)*Z1ST )*ZDECO
      ZQ =-(YDGSGEOM%GEMU(JROF)+PSCO(JROF,JLEV,YDTSCO%M_SINLA))*(PSCO(JROF,JLEV,YDTSCO%M_SINCO)*Z1ST )*ZDECO
      ZCA=PDSTRET*ZDI*(ZPSLAP*ZCOSL2-ZPCLAP*PSCO(JROF,JLEV,YDTSCO%M_SINLA)*ZZZ)*Z1STT
      ZSA=-ZYY*ZPCLAP*Z1STT
      PCCO(JROF,JLEV,YDTCCO%M_RQX)=ZP*ZCA+ZQ*ZSA
      PCCO(JROF,JLEV,YDTCCO%M_RQY)=ZQ*ZCA-ZP*ZSA

      ENDDO
    ENDIF

  ENDDO

  ELSE

!   ---- Using MASS library vector routines

    CALL ABOR1(' LARCHE: VMASS lib not yet coded with NSTTYP=2')

  ENDIF

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCHE',1,ZHOOK_HANDLE)

END SUBROUTINE LARCHE
