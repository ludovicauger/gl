!OCL  NOEVAL
SUBROUTINE CPDYN(CDCONF,&
 & LDVERCOR,&
 & KPROMVC,KSTART,KPROF,PDT,&
 & PUT0,PVT0,PTT0,PVORT0,PDIVT0,PTSOL,PQSOL,&
 & PUT0L,PVT0L,PTT0L,PTT0M,&
 & PSPT0L,PSPT0M,&
 & PGFL,&
 & PUT9,PVT9,&
 & PDIVT9,PTT9L,PTT9M,PSPT9L,PSPT9M,&
 & PGNORDL,PGNORDM,&
 & PRCORI,PRCORIC,PGM,PRATATH,PRATATX,&
 & PSDVBC,PKENE,PEVEL,PVVEL,PSGRTL,PSGRTM,&
 & PVCASRSF,PVCASRSH,PVCWF,&
 & PRES0,PRDELP,PKAP,&
 & PUT1,PVT1,PTT1,PSPT1,PGFLT1,&
 & PUSIC,PVSIC,PTSIC,PSPSIC,&
 & CDLOCK)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMCST   , ONLY : RA       ,RD       ,RETV
USE YOMCT0   , ONLY : LSPRT    ,LRFRIC
USE YOMDYN   , ONLY : BETADT   ,RKRF    ,LIMPF    ,LSIDG
USE YOMGEM   , ONLY : RSTRET
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOMPHY   , ONLY : NDPSFI   ,LMPHYS
USE YOMVX    , ONLY : VCFL
USE YOM_YGFL , ONLY : YGFL     ,YGFLC   ,YQ, YL, YI,YR, YS, YG

#ifdef DOC

!**** *CPDYN* - dynamic grid point calculations.

!     Purpose.
!     --------
!           Dynamic non-linear computations in grid-point space
!           for hydrostatic primitive equations and Eulerian scheme.

!           Remark (in particular when the thin layer hypothesis is relaxed):
!           input horizontal derivatives are the semi-reduced ones
!           (i.e. rssavnabla X = (rs/a) vnabla X = M vnabla' X, where "M" is
!           the mapping factor and "vnabla'" is the reduced gradient operator
!           available in spectral space); input divergence and
!           vorticity are the semi-reduced ones.

!           Additional remarks:
!           - notation "prehyds" is for hydrostatic surface pressure.
!           - for input and output upper air variables, values are on layers
!             if no other information is provided.

!**   Interface.
!     ----------
!        *CALL* *CPDYN(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          CDCONF   - "stepo" configuration for grid-point calculations.
!          LDVERCOR - .T./.F.: thin layer hypothesis relaxed/applied.
!          KPROMVC  - horizontal dimension for arrays used only if "lvercor=T".
!          KSTART   - first element of work.
!          KPROF    - depth of work.
!          PDT      - SL2TL or first timestep: timestep; otherwise 2*timestep.
!          PUT0     - U-component of the wind at t.
!          PVT0     - V-component of the wind at t.
!          PTT0     - temperature at t.
!          PVORT0   - semi-reduced vorticity at t ((rs/a) zeta = M**2 zeta').
!          PDIVT0   - semi-reduced divergence at t ((rs/a) D = M**2 D').
!          PTSOL    - surface temperature.
!          PQSOL    - surface specific humidity.
!          PUT0L    - semi-reduced zonal derivative of U-wind at t.
!          PVT0L    - semi-reduced zonal derivative of V-wind at t.
!          PTT0L    - semi-reduced zonal derivative of T at t.
!          PTT0M    - semi-reduced meridian derivative of T at t.
!          PSPT0L   - semi-reduced zonal derivative of the hydrostatic pressure
!                     prognostic variable at t (prehyds or ln(prehyds)).
!          PSPT0M   - semi-reduced merid. derivative of the hydrostatic pressure
!                     prognostic variable at t (prehyds or ln(prehyds)).
!          PGFL     - GFL variables at t and t-dt.
!          PUT9     - U-wind at t-dt.
!          PVT9     - V-wind at t-dt.
!          PDIVT9   - semi-reduced divergence at t-dt.
!          PTT9L    - semi-reduced zonal derivative of the t-dt temperature.
!          PTT9M    - semi-reduced meridian derivative of the t-dt temperature.
!          PSPT9L   - semi-reduced zonal derivative of the hydrostatic pressure
!                     prognostic variable at t-dt (prehyds or ln(prehyds)).
!          PSPT9M   - semi-reduced merid. derivative of the hydrostatic pressure
!                     prognostic variable at t-dt (prehyds or ln(prehyds)).
!          PGNORDL  - zonal component ("Gnordl") of the unit vector
!                     directed towards the true North pole.
!          PGNORDM  - meridian component ("Gnordm") of the unit vector
!                     directed towards the true North pole.
!          PRCORI   - Coriolis parameter "f = 2 Omega sin(theta)".
!          PRCORIC  - 2 Omega cos(theta).
!          PGM      - mapping factor.
!          PRATATH  - spherical geometry: 2 tan(theta_bne)/a
!                     (theta_bne = tilted but not stretched sphere latitude)
!                     plane geometry: 2 C (sin(theta) - K_L)/(a cos(theta))
!                     Used for curvature terms.
!          PRATATX  - spherical geometry: zero
!                     plane geometry: 2 S (sin(theta) - K_L)/(a cos(theta))
!                     Used for curvature terms.
!          PSDVBC   - vertical integral of divergence which appears in the RHS
!                     on continuity equation, including the "lrubc" and
!                     "delta m=1" contributions of (etadot (d prehyd/d eta)).
!          PKENE    - cinetic energy.
!          PEVEL    - "etadot (d prehyd/d eta)" on interlayers at t.
!          PVVEL    - "omega/prehyd" a t.
!          PSGRTL   - semi-reduced zonal component of the pressure force grad.
!          PSGRTM   - semi-reduced merid. component of the pressure force grad.
!          PVCASRSF - "a/rs" on layers at t.
!          PVCASRSH - "a/rs" on interlayers at t.
!          PVCWF    - pseudo-vertical velocity " W = Drs/Dt " on layers at t.
!          PRES0    - hydrostatic pressure on an interlayer at t.
!          PRDELP   - "1/(pressure depth of layers)" at t.
!          PKAP     - "R/cp" at t.

!        INPUT/OUTPUT:
!          PUT1     - t+dt term for the U-wind equation.
!                     (as input contains the non lagged physics).
!          PVT1     - t+dt term for the V-wind equation.
!                     (as input contains the non lagged physics).
!          PTT1     - t+dt term for the temperature equation.
!                     (as input contains the non lagged physics).
!          PSPT1    - t+dt term for the continuity equation.
!                     (as input contains the non lagged physics).
!          PGFLT1   - t+dt term for GFL variables equations.

!        OUTPUT:
!          PUSIC    - SI correction for U-wind equation.
!          PVSIC    - SI correction for V-wind equation.
!          PTSIC    - SI correction for temperature equation.
!          PSPSIC   - SI correction for continuity equation.

!        INPUT-TEST:
!          CDLOCK   - contains the name of the current subroutine;
!                     is used to check the number of dummy arguments.

!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE documentation

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 90-03-22
!        Modified 91-05-21 by A.Lasserre-Bigorry (scalar variables)
!        Modified 91-11-01 by F Rabier (U V formulation)
!        Modified 92-03-25 by V. Ducrocq and L. Spacek (vertical advection)
!        Modified 92-05-25 by D. Giard (no deltam if adiab. NNMI iteration)
!        Modified 92-07-08 by V. Ducrocq (introduction of a curvature term
!         in the U equation, and KGL1,KGL2,PRATATX in the call)
!        Modified 92-09-16 by D. Giard (deltam with NNMI and physics skipped)
!        Modified 92-10-30 by D. Giard (CDCONF='M' for diab. NNMI iteration)
!        Modified 92-11-16 by M. Hamrud ( semi-implicit corr. returned
!                                        separately, PUSIC etc.)
!        Modified 92-12-11 by K. YESSAD (surface specific humidity
!                necessary to compute vertical advection of q in the case
!                "delta m=1" is now an input dummy argument (PQSOL) computed
!                in CPQSOL).
!        Modified OCT 1993 by K. YESSAD: semi-implicit computations
!                                        with not reduced divergence.
!        Modified 93-09-06 by E.Bazile (Liquid Water)
!        Modified 94-05-13 by C. Temperton : spectral RT option
!        Modified 93-11-10 by R. EL Khatib (Non hydrostatic variables)
!        Modified 96-02-20 by L. Isaksen (Adapted for Message Passing)
!        Modified 98-01-08 by E. Holm (Ozone included)
!        Modified 99-09-17 by C. Temperton : add LIMPF option
!        Modified 99-11-15 by K. YESSAD:
!         - replace "psdiv" by "psdvbc" already containing the "lrubc"
!           and "delta m=1" contribution for term (ETADOT DP/DETA).
!         - some cleaning (comments, put dummy arguments in a more logical way,
!           remove useless dummy arguments).
!        Modified 00-08-07 by K. YESSAD:
!         - relaxation of thin layer hypothesis.
!         - correct false or ambiguous comments.
!        R. El Khatib : 01-08-07 Pruning options
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Modified 04-02-06: Y. Seity : new arguments to GPRCP   
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMVC 
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
LOGICAL           ,INTENT(IN)    :: LDVERCOR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVORT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSOL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQSOL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0L(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0L(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0L(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0M(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0L(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0M(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL(NPROMA,NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9L(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9M(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT9L(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT9M(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORIC(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRATATH(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRATATX(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSDVBC(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKENE(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVVEL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTM(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCASRSF(KPROMVC,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCASRSH(KPROMVC,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCWF(KPROMVC,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRES0(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAP(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT1(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLT1(NPROMA,NFLEVG,YGFL%NDIM1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUSIC(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVSIC(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTSIC(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPSIC(NPROMA) 
CHARACTER(LEN=5)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZR0   (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSID  (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSIDL (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSIDM (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSISP (NPROMA       )
REAL(KIND=JPRB) :: ZSISPL(NPROMA       )
REAL(KIND=JPRB) :: ZSISPM(NPROMA       )
REAL(KIND=JPRB) :: ZSIT  (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSITL (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSITM (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZTT0L (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZTT0M (NPROMA,NFLEVG)

REAL(KIND=JPRB) :: ZBDT, ZDT, ZED, ZUSA

INTEGER(KIND=JPIM) :: IPROFS, JLEV, JROF,JGFL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "gprcp.intfb.h"
#include "sigam.intfb.h"
#include "sitnu.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('CPDYN',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'CPDYN') CALL ABOR1('CPDYN: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    INTERMEDIATE QUANTITIES FOR EQUATIONS RHS
!              -----------------------------------------

!     ------------------------------------------------------------------

!*       2.    VERTICAL ADVECTION.
!              -------------------

! * U,V,T,GFL
!   Layers 1 to nflevg-1.

DO JLEV=1,NFLEVG-1
  DO JROF=KSTART,KPROF
    ZED=PDT*0.5_JPRB*PEVEL(JROF,JLEV)
    VCFL(JLEV)=MAX(VCFL(JLEV),ABS(ZED*PRDELP(JROF,JLEV)))
    PUT1(JROF,JLEV  )=PUT1(JROF,JLEV  )+&
     & (PUT0(JROF,JLEV  )-PUT0(JROF,JLEV+1))&
     & *ZED*PRDELP(JROF,JLEV  )  
    PUT1(JROF,JLEV+1)=PUT1(JROF,JLEV+1)+&
     & (PUT0(JROF,JLEV  )-PUT0(JROF,JLEV+1))&
     & *ZED*PRDELP(JROF,JLEV+1)  

    PVT1(JROF,JLEV  )=PVT1(JROF,JLEV  )+&
     & (PVT0(JROF,JLEV  )-PVT0(JROF,JLEV+1))&
     & *ZED*PRDELP(JROF,JLEV  )  
    PVT1(JROF,JLEV+1)=PVT1(JROF,JLEV+1)+&
     & (PVT0(JROF,JLEV  )-PVT0(JROF,JLEV+1))&
     & *ZED*PRDELP(JROF,JLEV+1)  

    PTT1(JROF,JLEV  )=PTT1(JROF,JLEV  )+&
     & (PTT0(JROF,JLEV  )-PTT0(JROF,JLEV+1))&
     & *ZED*PRDELP(JROF,JLEV  )  
    PTT1(JROF,JLEV+1)=PTT1(JROF,JLEV+1)+&
     & (PTT0(JROF,JLEV  )-PTT0(JROF,JLEV+1))&
     & *ZED*PRDELP(JROF,JLEV+1)  
  ENDDO
ENDDO

DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LADV) THEN
    DO JLEV=1,NFLEVG-1
      DO JROF=KSTART,KPROF
        ZED=PDT*0.5_JPRB*PEVEL(JROF,JLEV)
        PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)=PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)+&
         & (PGFL(JROF,JLEV,YGFLC(JGFL)%MP)-PGFL(JROF,JLEV+1,YGFLC(JGFL)%MP))&
         & *ZED*PRDELP(JROF,JLEV  )  
        PGFLT1(JROF,JLEV+1,YGFLC(JGFL)%MP1)=&
         & PGFLT1(JROF,JLEV+1,YGFLC(JGFL)%MP1)+&
         & (PGFL(JROF,JLEV,YGFLC(JGFL)%MP)-PGFL(JROF,JLEV+1,YGFLC(JGFL)%MP))&
         & *ZED*PRDELP(JROF,JLEV+1)  
      ENDDO
    ENDDO
  ENDIF
ENDDO

! * U,V,T,GFL
!   Bottom layer.

IF ((LMPHYS.OR.LEPHYS) .AND. .NOT.LAGPHY) THEN
  IF ( NDPSFI == 1.AND. CDCONF /= 'E' .AND. CDCONF /= 'F' ) THEN
    DO JROF=KSTART,KPROF
      ZED = PDT* PRDELP(JROF,NFLEVG)* PEVEL(JROF,NFLEVG)
      PUT1(JROF,NFLEVG) =PUT1(JROF,NFLEVG) + ZED* PUT0(JROF,NFLEVG)
      PVT1(JROF,NFLEVG) =PVT1(JROF,NFLEVG) + ZED* PVT0(JROF,NFLEVG)
      PTT1(JROF,NFLEVG) =PTT1(JROF,NFLEVG) -&
       & ZED* (PTSOL(JROF) - PTT0(JROF,NFLEVG))  
! Special treatment for q
      PGFLT1(JROF,NFLEVG,YQ%MP1) = PGFLT1(JROF,NFLEVG,YQ%MP1) -&
       & ZED* (PQSOL(JROF) - PGFL(JROF,NFLEVG,YQ%MP))   
    ENDDO

    DO JGFL=1,YGFL%NUMFLDS
      IF(JGFL == YQ%MP) CYCLE
      IF(YGFLC(JGFL)%LADV) THEN
        DO JROF=KSTART,KPROF
          ZED = PDT* PRDELP(JROF,NFLEVG)* PEVEL(JROF,NFLEVG)
          PGFLT1(JROF,NFLEVG,YGFLC(JGFL)%MP1) = &
           & PGFLT1(JROF,NFLEVG,YGFLC(JGFL)%MP1)+&
           & ZED*PGFL(JROF,NFLEVG,YGFLC(JGFL)%MP)  
        ENDDO
      ENDIF
    ENDDO

  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       3.    CASE "LSPRT".
!              -------------

! * Convert gradients of 'TV' to gradients of T if necessary.
!   If no gradient of Q approximate (for EUL NMI)

IF (LSPRT) THEN
  CALL GPRCP(NPROMA,KSTART,KPROF,NFLEVG,PGFL(1,1,YQ%MP),&
   & PGFL(1,1,YI%MP),PGFL(1,1,YL%MP),PGFL(1,1,YR%MP),&
   & PGFL(1,1,YS%MP),PGFL(1,1,YG%MP),ZSITL,ZR0,ZSITM)  
! (ZSITL and ZSITM used as scratch space)
  DO JLEV=1,NFLEVG
    IF(YQ%LCDERS) THEN
      DO JROF=KSTART,KPROF
        ZTT0L(JROF,JLEV)=RD*(PTT0L(JROF,JLEV)-RETV*PTT0(JROF,JLEV)&
         & *PGFL(JROF,JLEV,YQ%MPL))/ZR0(JROF,JLEV)  
        ZTT0M(JROF,JLEV)=RD*(PTT0M(JROF,JLEV)-RETV*PTT0(JROF,JLEV)&
         & *PGFL(JROF,JLEV,YQ%MPM))/ZR0(JROF,JLEV)  
      ENDDO
    ELSE
      DO JROF=KSTART,KPROF
        ZTT0L(JROF,JLEV)=RD*PTT0L(JROF,JLEV)/ZR0(JROF,JLEV)
        ZTT0M(JROF,JLEV)=RD*PTT0M(JROF,JLEV)/ZR0(JROF,JLEV)
      ENDDO
    ENDIF
  ENDDO
ELSE
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZTT0L(JROF,JLEV)=PTT0L(JROF,JLEV)
      ZTT0M(JROF,JLEV)=PTT0M(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       4.    HORIZONTAL ADVECTION, CURVATURE AND CORIOLIS TERMS.
!              ---------------------------------------------------

! * Remarks for "lvercor=.true." option:
!   a/ an additional multiplication by "a/rs"
!      has to be introduced to obtain the geographical horizontal derivatives
!      "vnabla X" (resp. divergence, vorticity, horizontal curvature terms)
!      from the semi-reduced horizontal derivatives "rssavnabla X"
!      (resp. divergence, vorticity, horizontal curvature terms)
!      entering this routine. 
!   b/ some "W" terms (Coriolis contribution "-2 Omega vec W vec(k)" and
!      curvature term "-W/rs vec(V)") must be added to the RHS of horizontal
!      wind equation.

ZUSA=1.0_JPRB/RA

! * U,V,T,GFL

IF (LDVERCOR) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF

      ZDT=PDT*PVCASRSF(JROF,JLEV)

      PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
       & +PDT*&
       & ((PVCASRSF(JROF,JLEV)*PVORT0(JROF,JLEV)+PRCORI(JROF))*PVT0(JROF,JLEV))&
       & +ZDT* (-PVT0(JROF,JLEV)*PVT0L(JROF,JLEV)&
       & -PUT0(JROF,JLEV)*PUT0L(JROF,JLEV)&
       & +PKENE(JROF,JLEV)*PRATATX(JROF))&
       & +PDT*(-ZUSA*PVCASRSF(JROF,JLEV)*PVCWF(JROF,JLEV)*PUT0(JROF,JLEV)&
       & -PGNORDM(JROF)*PRCORIC(JROF)*PVCWF(JROF,JLEV))  

      PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
       & +PDT*&
       & (-PVCASRSF(JROF,JLEV)*PDIVT0(JROF,JLEV)*PVT0(JROF,JLEV)&
       & -PRCORI(JROF)*PUT0(JROF,JLEV))&
       & +ZDT* (-PUT0(JROF,JLEV)*PVT0L(JROF,JLEV)&
       & +PVT0(JROF,JLEV)*PUT0L(JROF,JLEV)&
       & -PKENE(JROF,JLEV)*PRATATH(JROF))&
       & +PDT*(-ZUSA*PVCASRSF(JROF,JLEV)*PVCWF(JROF,JLEV)*PVT0(JROF,JLEV)&
       & +PGNORDL(JROF)*PRCORIC(JROF)*PVCWF(JROF,JLEV))  

      PTT1(JROF,JLEV)=PTT1(JROF,JLEV)&
       & -ZDT*(ZTT0L(JROF,JLEV)*PUT0(JROF,JLEV)&
       & +ZTT0M(JROF,JLEV)*PVT0(JROF,JLEV))  
    ENDDO
  ENDDO

  DO JGFL=1,YGFL%NUMFLDS
    IF(YGFLC(JGFL)%LCDERS .AND. YGFLC(JGFL)%LADV) THEN
      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          ZDT=PDT*PVCASRSF(JROF,JLEV)
          PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)=&
           & PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)-ZDT* &
           & (PGFL(JROF,JLEV,YGFLC(JGFL)%MPL)*PUT0(JROF,JLEV)&
           & +PGFL(JROF,JLEV,YGFLC(JGFL)%MPM)*PVT0(JROF,JLEV))  
        ENDDO
      ENDDO
    ENDIF
  ENDDO

ELSE
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF

      PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
       & +PDT* ((PVORT0(JROF,JLEV)+PRCORI(JROF))*PVT0(JROF,JLEV)&
       & -PVT0(JROF,JLEV)*PVT0L(JROF,JLEV)&
       & -PUT0(JROF,JLEV)*PUT0L(JROF,JLEV)&
       & +PKENE(JROF,JLEV)*PRATATX(JROF))  

      PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
       & +PDT* (-PDIVT0(JROF,JLEV)*PVT0(JROF,JLEV)&
       & -PRCORI(JROF)*PUT0(JROF,JLEV)&
       & -PUT0(JROF,JLEV)*PVT0L(JROF,JLEV)&
       & +PVT0(JROF,JLEV)*PUT0L(JROF,JLEV)&
       & -PKENE(JROF,JLEV)*PRATATH(JROF))  

      PTT1(JROF,JLEV)=PTT1(JROF,JLEV)&
       & -PDT*(ZTT0L(JROF,JLEV)*PUT0(JROF,JLEV)&
       & +ZTT0M(JROF,JLEV)*PVT0(JROF,JLEV))  
    ENDDO
  ENDDO

  DO JGFL=1,YGFL%NUMFLDS
    IF(YGFLC(JGFL)%LCDERS .AND. YGFLC(JGFL)%LADV) THEN
      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)=&
           & PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)-PDT* &
           & (PGFL(JROF,JLEV,YGFLC(JGFL)%MPL)*PUT0(JROF,JLEV)&
           & +PGFL(JROF,JLEV,YGFLC(JGFL)%MPM)*PVT0(JROF,JLEV))  
        ENDDO
      ENDDO
    ENDIF
  ENDDO
           
ENDIF

!     ------------------------------------------------------------------

!*       5.    SEMI-IMPLICIT.
!              --------------

ZBDT=0.0_JPRB
IF (CDCONF == 'A'.OR.CDCONF == 'B') THEN
  ZBDT=BETADT
ELSEIF (CDCONF == 'E'.OR.CDCONF == 'F') THEN
  ZBDT=0.0_JPRB
ENDIF

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    IF (LSIDG) THEN
      ZSID(JROF,JLEV)=PDIVT9(JROF,JLEV)-2.0_JPRB*PDIVT0(JROF,JLEV)
    ELSE
      ZSID(JROF,JLEV)=(PDIVT9(JROF,JLEV)-2.0_JPRB*PDIVT0(JROF,JLEV))&
       & * RSTRET * RSTRET /(PGM(JROF)*PGM(JROF))  
    ENDIF
    ZSITL(JROF,JLEV)=PTT9L(JROF,JLEV)-2*PTT0L(JROF,JLEV)
    ZSITM(JROF,JLEV)=PTT9M(JROF,JLEV)-2*PTT0M(JROF,JLEV)
  ENDDO
ENDDO

DO JROF=KSTART,KPROF
  ZSISPL(JROF)=PSPT9L(JROF)-2*PSPT0L(JROF)
  ZSISPM(JROF)=PSPT9M(JROF)-2*PSPT0M(JROF)
ENDDO

IPROFS=KPROF-KSTART+1
CALL SITNU(NPROMA,1,ZSID(KSTART,1),ZSIT(KSTART,1),ZSISP(KSTART),IPROFS)
CALL SIGAM(NPROMA,1,ZSIDL(KSTART,1),ZSITL(KSTART,1),ZSISPL(KSTART),IPROFS)
CALL SIGAM(NPROMA,1,ZSIDM(KSTART,1),ZSITM(KSTART,1),ZSISPM(KSTART),IPROFS)

IF (LIMPF) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZSIDL(JROF,JLEV)=ZSIDL(JROF,JLEV) &
       & -PRCORI(JROF)*(PVT9(JROF,JLEV)-2.0_JPRB*PVT0(JROF,JLEV))  
      ZSIDM(JROF,JLEV)=ZSIDM(JROF,JLEV) &
       & +PRCORI(JROF)*(PUT9(JROF,JLEV)-2.0_JPRB*PUT0(JROF,JLEV))  
    ENDDO
  ENDDO
ENDIF

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    PUSIC(JROF,JLEV)= -ZBDT*ZSIDL(JROF,JLEV)*PDT*0.5_JPRB
    PVSIC(JROF,JLEV)= -ZBDT*ZSIDM(JROF,JLEV)*PDT*0.5_JPRB
    PTSIC(JROF,JLEV)= -ZBDT*ZSIT(JROF,JLEV)*PDT*0.5_JPRB
  ENDDO
ENDDO

DO JROF=KSTART,KPROF
  PSPSIC(JROF)= -ZBDT*ZSISP(JROF)*PDT*0.5_JPRB
ENDDO

! * For "spectral RT" option, adjust semi-implicit term in
!   T-equation to compensate for later multiplication by R/Rd

IF (LSPRT) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PTSIC(JROF,JLEV)=RD*PTSIC(JROF,JLEV)/ZR0(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       6.    TEMPORAL ADVANCE: ADD EXPLICIT RHS PART OTHER THAN ADVECTION.
!              -------------------------------------------------------------

! * Add pressure gradient term in the horizontal wind equation.
IF (LDVERCOR) THEN
! convert semi-reduced pressure gradient term into geographic pressure
! gradient term before adding by multiplying it by "a/rs".
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PUT1(JROF,JLEV)=PUT1(JROF,JLEV)-PDT*PVCASRSF(JROF,JLEV)*PSGRTL(JROF,JLEV)
      PVT1(JROF,JLEV)=PVT1(JROF,JLEV)-PDT*PVCASRSF(JROF,JLEV)*PSGRTM(JROF,JLEV)
    ENDDO
  ENDDO
ELSE
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PUT1(JROF,JLEV)=PUT1(JROF,JLEV)-PDT*PSGRTL(JROF,JLEV)
      PVT1(JROF,JLEV)=PVT1(JROF,JLEV)-PDT*PSGRTM(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

! * Add Rayleigh friction in the horizontal wind equation.
IF(LRFRIC) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PUT1(JROF,JLEV)=PUT1(JROF,JLEV)-PDT* RKRF(JLEV)*PUT0(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

! * Add conversion term in the temperature equation.
DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    PTT1(JROF,JLEV)=PTT1(JROF,JLEV)&
     & +PDT*PKAP(JROF,JLEV)*PTT0(JROF,JLEV)*PVVEL(JROF,JLEV)  
  ENDDO
ENDDO

! * Add the vertical integral of divergence with the "lrubc" and "delta m=1"
!   contributions in the continuity equation.
IF (LDVERCOR) THEN
! the vertical integral of divergence has to be multiplied by
! "a**2/rs[surf]**2" before adding.
  PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF) &
   & -PDT*PVCASRSH(KSTART:KPROF,NFLEVG)*PVCASRSH(KSTART:KPROF,NFLEVG)&
   & *PSDVBC(KSTART:KPROF,NFLEVG)/PRES0(KSTART:KPROF,NFLEVG)  
ELSE
  PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF) &
   & -PDT*PSDVBC(KSTART:KPROF,NFLEVG)/PRES0(KSTART:KPROF,NFLEVG)  
ENDIF


!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPDYN',1,ZHOOK_HANDLE)
END SUBROUTINE CPDYN
