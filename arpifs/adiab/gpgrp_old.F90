!OCL  NOEVAL
SUBROUTINE GPGRP_OLD(LDNEWGRP,LDVERCOR,&
 & KPROMA,KPROMVC,KSTART,KPROF,KFLEV,PVC,PVBH,&
 & PRT,PRTL,PRTM,PREL,PREM,&
 & PRPRE,PRPP,PLNPR,PLNPRL,PLNPRM,PALPH,PALPHPLL,PALPHPLM,&
 & POROGL,POROGM,&
 & PVCTSF,PVCTSFL,PVCTSFM,PVCMUSF,PVCMUSFL,PVCMUSFM,&
 & PSGRTL,PSGRTM,PRPREF,&
 & CDLOCK &
 & )  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RD
USE YOMDYN   , ONLY : NDLNPR
USE YOMGEM   , ONLY : VDELB,  VBF,  VRDETAH
USE YOMCVER  , ONLY : LVERTFE

#ifdef DOC
!**** *GPGRP_OLD* - Computation of the pressure gradient force term used in the
!                   RHS of the horizontal wind equation in the hydrostatic
!                   model.
!                   This term is computed on model layers.

!     Purpose.
!     --------

!     1/ Thin layer hypothesis:

!        Expression of this term is:

!         vnabla Phi_s
!         + vnabla {int[prehyd'=prehyds to prehyd] (-RT/prehyd') d prehyd'}
!         + RT (vnabla prehyd)/prehyd

!        where: 
!         - "vnabla" is the horizontal gradient operator.
!         - "Phi_s = g z[surf]" is the surface orography.
!         - "prehyd" is the hydrostatic pressure.
!         - "prehyds" is the surface hydrostatic pressure.
!         - "R" is the air constant (including water contribution).
!         - "T" is the temperature.

!        Discretisation of the pressure gradient term on layer "l" writes,
!        if lvertfe=.false.:

!        vnabla Phi_s
!        + sum[k=L to k=l+1] (vnabla(RT))[k] delta[k]
!        + sum[k=L to k=l+1] (RT)[k] (vnabla(delta))[k]
!        + (vnabla(RT))[l] alpha[l]
!        + (RT)[l] ((vnabla(alpha))[l] + (vnabla(prehyd)/prehyd)[l])

!        "alpha[l]" and "delta[l]" are computed in routine "gpxyb" and
!        have discretisations depending on the integer variable "NDLNPR".

!        The option "ldnewgrp=.false." computes in a hidden way
!        the intermediate quantities
!        "(vnabla(alpha))[k] + (vnabla(prehyd)/prehyd)[k]"
!        and "(vnabla(delta))[k]".
!        The option "ldnewgrp=.true." uses the quantities
!        "(vnabla(alpha))[k] + (vnabla(prehyd)/prehyd)[k]"
!        and "(vnabla(delta))[k]" pre-computed in "GPGRXYB".
!        These quantities have discretisations depending on the integer
!        variable "NDLNPR".

!     2/ No thin layer hypothesis:

!        New quantities have been introduced.
!        - "rs" is a pesudo-radius which only depends on the hydrostatic
!          pressure. It is generally different from the mean Earh radius "a"
!          excepted for a reference pressure. Its expression involves a
!          reference profile of temperature "Ts" which depends only on the
!          hydrostatic pressure.
!          "rs" is computed and described in routine "GPVCRS".
!          "Ts" is computed and described in routine "GPVCTS".
!        - Taking account of the vertical contribution of Coriolis term
!          it introduces new "mu_s" terms.
!          "mu_s" is computed and described in routine "GPVCMUS".

!        Consequences:
!        - the geographic horizontal gradient "vnabla" is replaced by a
!          semi-reduced horizontal gradient "rssavnabla", with the
!          relationship:
!           rssavnabla X = (rs/a) vnabla X = M vnabla' X
!          where "M" is the mapping factor and "vnabla'" is the reduced
!          gradient available at the end of the spectral transforms.
!        - this routine computes the semi-reduced "pressure gradient term"
!          and the final multiplication by (a/rs) necessary to obtain the
!          geographical "pressure gradient term" will be done in the
!          parts of code using it (routines computing the RHS of equations)
!        - there are additional "mu_s" terms in the pressure gradient term.

!        Expression of this term is now:

!         rssavnabla Phi_s
!         + rssavnabla {int[prehyd'=prehyds to prehyd] (-RT/prehyd') d prehyd'}
!         + rssavnabla {int[prehyd'=prehyds to prehyd]
!           (-mu_s Rd Ts/prehyd') d prehyd'}
!         + RT (rssavnabla prehyd)/prehyd
!         + mu_s Rd Ts (rssavnabla prehyd)/prehyd

!        Expression:
!         Phi_s + {int[prehyd'=prehyds to prehyd] (-RT/prehyd') d prehyd'}
!         + {int[prehyd'=prehyds to prehyd] (-mu_s Rd Ts/prehyd') d prehyd'}
!        defines the total geopotential "Phi" (which is now different from "gz")

!        Discretisation of the "RT" terms is he same as with the thin layer
!        hypothesis (replace "vnabla" by "rssavnabla").

!        Discretisation of the sum of "mu_s" terms on layer "l" follows,
!        if lvertfe=.false.:

!          sum[k=L to k=l+1] Rd mu_s (rssavnabla(Ts))[k] delta[k]
!        + sum[k=L to k=l+1] Rd Ts (rssavnabla(mu_s))[k] delta[k]
!        + sum[k=L to k=l+1] Rd mu_s[k] Ts[k] (rssavnabla(delta))[k]
!        + Rd mu_s (rssavnabla(Ts))[l] alpha[l]
!        + Rd Ts (rssavnabla(mu_s))[l] alpha[l]
!        + Rd mu_s[l] Ts[l] ((vnabla(alpha))[l] + (vnabla(prehyd)/prehyd)[l])

!     ------------------------------------------------------------------------

!     The options currently available are:
!     ldnewgrp=.false.: 
!     * ldvercor=.false. only.
!     * lvertfe=.false. and lvertfe=.true.
!     * remark: code for ldnewgrp=.false. will probably disppear in the future
!       so the lvertfe=.true. code will have to be reported on the
!       ldnewgrp=.true. code.
!     ldnewgrp=.true.:
!     * ldvercor=.false. and ldvercor=.true.
!     * lvertfe=.false. only.

!     ------------------------------------------------------------------------

!     This routine is obsolescent, it has to be replaced by the new version
!     of GPGRP which treats both the NH and the hydrostatic cases, and
!     uses data already precomputed in GPGRXYB (rssavnabla(delta) and
!     rssavnabla(alpha)) and GPGRGEO (rssavnabla[gz]).

!     ------------------------------------------------------------------------

!**   Interface.
!     ----------
!        *CALL* *GPGRP_OLD(...)

!        Explicit arguments :
!        --------------------
!         * INPUT:
!           LDNEWGRP     : .F./.T.: old/new code to compute (psgrtl,psgrtm)
!           LDVERCOR     : .T./.F.: thin layer hypothesis relaxed/applied
!           KPROMA       : horizontal dimension
!           KPROMVC      : hor. dimension for arrays used only if "lvercor=T".
!           KSTART       : start of work
!           KPROF        : working length
!           KFLEV        : number of levels
!           PVC          : A[lbar]*B[lbar-1] - A[lbar-1]*B[lbar]
!           PVBH         : B[lbar] on interlayers
!           PRT          : "R(air)*temperature" on layers
!           PRTL         : zonal component of "rssavnabla (RT)" on layers
!           PRTM         : meridian component of "rssavnabla (RT)" on layers
!           PREL         : zonal component of "rssavnabla prehyds"
!           PREM         : meridian component of "rssavnabla prehyds"
!           PRPRE        : 1./(prehyd[lbar]) (on interlayers) 
!           PRPREF       : 1./(prehyd[l]) (on layers)
!           PRPP         : 1./((prehyd[lbar])*(prehyd[lbar-1]))
!           PLNPR        : "delta" on layers (is equal to
!                          "log(prehyd[lbar]/prehyd[lbar-1])" if "ndlnpr=0")
!           PLNPRL       : zonal component of "rssavnabla delta" on layers
!           PLNPRM       : meridian component of "rssavnabla delta" on layers
!           PALPH        : "alpha" on layers
!           PALPHPLL     : zonal component of "rssavnabla (alpha + log prehyd)"
!                          on layers
!           PALPHPLM     : meridian component "rssavnabla (alpha + log prehyd)"
!                          on layers
!           POROGL       : zonal component of "rssavnabla(surf orography)"
!           POROGM       : meridian component of "rssavnabla(surf orography)"
!           PVCTSF       : reference temperature "Ts" on layers
!           PVCTSFL      : zonal component of "rssavnabla Ts" on layers
!           PVCTSFM      : meridian component of "rssavnabla Ts" on layers
!           PVCMUSF      : "mu_s" on layers
!           PVCMUSFL     : zonal component of "rssavnabla mu_s", on layers
!           PVCMUSFM     : meridian component of "rssavnabla mu_s", on layers

!         * OUTPUT:
!           PSGRTL       : zonal comp. of pressure (semi-reduced)
!                          gradient force
!           PSGRTM       : meridian comp. of pressure (semi-reduced)
!                          gradient force

!         * INPUT-TEST:
!           CDLOCK       : contains the name of the current subroutine;
!                          is used to check the number of dummy arguments.

!        Implicit arguments :   None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.    None.
!     ----------

!     Reference.
!     ----------
!        See  documentation Arpege ALGORITHME CHAPITRE 6 paragraphe 6

!     Author.
!     -------
!        Florence Rabier

!     Modifications.
!     --------------
!        Original : 91-11-01
!        Modified : 94-10-11 by Radmila Bubnova: correction in the case
!                            of the other approximation of d (ln p).
!        Modified by K. YESSAD (AUGUST 2000):
!         - correct false or ambiguous comments.
!         - add comments.
!         - relaxation of thin layer hypothesis.
!         - new way of coding to isolate the quantities
!           "rssavnabla alpha + log prehyd" and "rssavnabla delta" which
!           are the only ones depending on "ndlnpr".
!        00-12-18 C. Fischer : merge karim's ldvercor with ecmwf's lvertfe
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        K. Yessad        Dec 2004 Renaming GPGRP into GPGRP_OLD
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMVC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
LOGICAL           ,INTENT(IN)    :: LDNEWGRP 
LOGICAL           ,INTENT(IN)    :: LDVERCOR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVC(KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVBH(0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTM(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRPRE(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRPP(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPRL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPRM(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALPH(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALPHPLL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALPHPLM(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCTSF(KPROMVC,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCTSFL(KPROMVC,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCTSFM(KPROMVC,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCMUSF(KPROMVC,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCMUSFL(KPROMVC,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCMUSFM(KPROMVC,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSGRTL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSGRTM(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRPREF(KPROMA,KFLEV) 
CHARACTER(LEN=9)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZGPHL(KPROMA,0:KFLEV), ZGPHM(KPROMA,0:KFLEV)
REAL(KIND=JPRB) :: ZINL(KPROMA,KFLEV) , ZINM(KPROMA,KFLEV)

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZGT, ZRDELP, ZRT
REAL(KIND=JPRB) :: ZVCRDMUSTSF, ZVCRDMUSTSFL, ZVCRDMUSTSFM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "verint.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPGRP_OLD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'GPGRP_OLD') CALL ABOR1('GPGRP_OLD: BAD NUMBER OF ARGUMENTS!')

!     check for non-supported non-merged configurations

IF ((LDVERCOR.OR.LDNEWGRP).AND.LVERTFE) CALL ABOR1('GPGRP_OLD: BAD OPTIONS')

!     ------------------------------------------------------------------

!*       1.    SUMMATION OF GRAD(PHI) AND FINAL TERM COMPUTATION
!              -------------------------------------------------

!     Old way of computing, code currently valid only for "lvercor=F".
!     Both options lvertfe=.false. and lvertfe=.true. are present.

IF (.NOT.LDNEWGRP) THEN

  IF(NDLNPR == 0) THEN

    IF(LVERTFE) THEN
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          ZGT=-PRT(JROF,JLEV)*(VDELB(JLEV)-PLNPR(JROF,JLEV)*&
           & VBF(JLEV))*PRPREF(JROF,JLEV)  
          ZINL(JROF,JLEV)=(-PLNPR(JROF,JLEV)*PRTL(JROF,JLEV)&
           & +ZGT*PREL(JROF))*VRDETAH(JLEV)  
          ZINM(JROF,JLEV)=(-PLNPR(JROF,JLEV)*PRTM(JROF,JLEV)&
           & +ZGT*PREM(JROF))*VRDETAH(JLEV)  
        ENDDO
      ENDDO
      CALL VERINT(KPROMA,KSTART,KPROF,KFLEV,ZINL,ZGPHL,1)
      CALL VERINT(KPROMA,KSTART,KPROF,KFLEV,ZINM,ZGPHM,1)
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          PSGRTL(JROF,JLEV)=ZGPHL(JROF,JLEV-1)+POROGL(JROF)
          PSGRTM(JROF,JLEV)=ZGPHM(JROF,JLEV-1)+POROGM(JROF)
        ENDDO
      ENDDO
    ELSE
      DO JROF=KSTART,KPROF
        ZGPHL(JROF,KFLEV)=POROGL(JROF)
        ZGPHM(JROF,KFLEV)=POROGM(JROF)
      ENDDO
      DO JLEV=KFLEV,2,-1
        DO JROF=KSTART,KPROF
          ZGT=PRT(JROF,JLEV)*PVC(JLEV)*PRPP(JROF,JLEV)
          ZGPHL(JROF,JLEV-1)= ZGPHL(JROF,JLEV)&
           & +PLNPR(JROF,JLEV)*PRTL(JROF,JLEV)&
           & -ZGT*PREL(JROF)  
          ZGPHM(JROF,JLEV-1)= ZGPHM(JROF,JLEV)&
           & +PLNPR(JROF,JLEV)*PRTM(JROF,JLEV)&
           & -ZGT*PREM(JROF)  
        ENDDO
      ENDDO
    ENDIF

  ELSEIF(NDLNPR == 1) THEN

    IF(LVERTFE) THEN
      CALL ABOR1(' LVERTFE=.T. INCOMPATIBLE WITH NDLNPR == 1')
    ENDIF
    DO JROF=KSTART,KPROF
      ZGPHL(JROF,KFLEV)=POROGL(JROF)
      ZGPHM(JROF,KFLEV)=POROGM(JROF)
    ENDDO

    DO JLEV=KFLEV,2,-1
      DO JROF=KSTART,KPROF
        ZGT=PRT(JROF,JLEV)*PVC(JLEV)*PRPP(JROF,JLEV)*(1.0_JPRB+0.5_JPRB*&
         & PLNPR(JROF,JLEV)-PALPH(JROF,JLEV))  
        ZGPHL(JROF,JLEV-1)= ZGPHL(JROF,JLEV)&
         & +PLNPR(JROF,JLEV)*PRTL(JROF,JLEV)&
         & -ZGT*PREL(JROF)  
        ZGPHM(JROF,JLEV-1)= ZGPHM(JROF,JLEV)&
         & +PLNPR(JROF,JLEV)*PRTM(JROF,JLEV)&
         & -ZGT*PREM(JROF)  
      ENDDO
    ENDDO

  ENDIF

! old section 2

  IF(NDLNPR == 0) THEN

!   GRAD(alpha*R*T)+R*T*GRAD(LOGP)=alpha*R*GRAD(T)+R*T*GRAD(LOGP(K+1/2))  
!     alpha=LOG(P(K+1/2))-LOG(P(K))

    IF(LVERTFE) THEN
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          ZRT=PRT(JROF,JLEV)*VBF(JLEV)*PRPREF(JROF,JLEV)
          PSGRTL(JROF,JLEV)= PSGRTL(JROF,JLEV)+ZRT*PREL(JROF)
          PSGRTM(JROF,JLEV)= PSGRTM(JROF,JLEV)+ZRT*PREM(JROF)
        ENDDO
      ENDDO
    ELSE
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          ZRT=PRT(JROF,JLEV)*PVBH(JLEV)*PRPRE(JROF,JLEV)
          PSGRTL(JROF,JLEV)= ZGPHL(JROF,JLEV)+PALPH(JROF,JLEV)&
           & *PRTL(JROF,JLEV)+ZRT*PREL(JROF)  
          PSGRTM(JROF,JLEV)= ZGPHM(JROF,JLEV)+PALPH(JROF,JLEV)&
           & *PRTM(JROF,JLEV)+ZRT*PREM(JROF)  
        ENDDO
      ENDDO
    ENDIF

  ELSEIF(NDLNPR == 1) THEN

    IF(LVERTFE) THEN
      CALL ABOR1(' LVERTFE=.T. INCOMPATIBLE WITH NDLNPR == 1')
    ENDIF
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZRDELP = SQRT(PRPP(JROF,JLEV))/PLNPR(JROF,JLEV)
        ZRT=PRT(JROF,JLEV)*(PVBH(JLEV)+(0.5_JPRB*PLNPR(JROF,JLEV)-&
         & PALPH(JROF,JLEV))*PVC(JLEV)*ZRDELP)*PRPRE(JROF,JLEV)  
        PSGRTL(JROF,JLEV)= ZGPHL(JROF,JLEV)+PALPH(JROF,JLEV)&
         & *PRTL(JROF,JLEV)+ZRT*PREL(JROF)  
        PSGRTM(JROF,JLEV)= ZGPHM(JROF,JLEV)+PALPH(JROF,JLEV)&
         & *PRTM(JROF,JLEV)+ZRT*PREM(JROF)  
      ENDDO
    ENDDO

  ENDIF

ENDIF ! end case (ldnewgrp=false).

!     ------------------------------------------------------------------

!*       2.    SUMMATION OF GRAD(PHI) AND FINAL TERM COMPUTATION
!              -------------------------------------------------

!     New way of computing. Contrary to the case "ldnewgrp=false"
!     we try to isolate the calculation of "rssavnabla alpha" and
!     "rssavnabla alpha + log prehyd" on layers, because that mades the code
!     more readable and this is actually the only part of the code which 
!     depends on "ndlnpr".
!     Calculation of "rssavnabla alpha" and "rssavnabla alpha + log prehyd"
!     on layers has been moved in "gpgrxyb".
!     This new way of coding normally gives the same results for "ndlnpr=0".
!     Code is provided for "ldvercor=false" and "ldvercor=true", and
!     lvertfe=.false. (but not lvertfe=.true.).

IF (LDNEWGRP) THEN

!*    2.1 Calculation of "rssavnabla Phi" on interlayers.
!         ("delta" and "rssavnabla delta" terms contributions.

  DO JROF=KSTART,KPROF
    ZGPHL(JROF,KFLEV)=POROGL(JROF)
    ZGPHM(JROF,KFLEV)=POROGM(JROF)
  ENDDO

  IF (LDVERCOR) THEN

    DO JLEV=KFLEV,2,-1
      DO JROF=KSTART,KPROF
        ZVCRDMUSTSF=RD*PVCTSF(JROF,JLEV)*PVCMUSF(JROF,JLEV)
        ZVCRDMUSTSFL=RD*(&
         & PVCTSF(JROF,JLEV)*PVCMUSFL(JROF,JLEV) &
         & +PVCMUSF(JROF,JLEV)*PVCTSFL(JROF,JLEV))  
        ZVCRDMUSTSFM=RD*(&
         & PVCTSF(JROF,JLEV)*PVCMUSFM(JROF,JLEV) &
         & +PVCMUSF(JROF,JLEV)*PVCTSFM(JROF,JLEV))  
        ZGPHL(JROF,JLEV-1)= ZGPHL(JROF,JLEV)&
         & +PLNPR(JROF,JLEV)*(ZVCRDMUSTSFL+PRTL(JROF,JLEV))&
         & +PLNPRL(JROF,JLEV)*(ZVCRDMUSTSF+PRT(JROF,JLEV))  
        ZGPHM(JROF,JLEV-1)= ZGPHM(JROF,JLEV)&
         & +PLNPR(JROF,JLEV)*(ZVCRDMUSTSFM+PRTM(JROF,JLEV))&
         & +PLNPRM(JROF,JLEV)*(ZVCRDMUSTSF+PRT(JROF,JLEV))  
      ENDDO
    ENDDO

  ELSE

    DO JLEV=KFLEV,2,-1
      DO JROF=KSTART,KPROF
        ZGPHL(JROF,JLEV-1)= ZGPHL(JROF,JLEV)&
         & +PLNPR(JROF,JLEV)*PRTL(JROF,JLEV)&
         & +PLNPRL(JROF,JLEV)*PRT(JROF,JLEV)  
        ZGPHM(JROF,JLEV-1)= ZGPHM(JROF,JLEV)&
         & +PLNPR(JROF,JLEV)*PRTM(JROF,JLEV)&
         & +PLNPRM(JROF,JLEV)*PRT(JROF,JLEV)  
      ENDDO
    ENDDO

  ENDIF

!*    2.2 Calculation of the "RT" terms in the pressure gradient term:
!         "alpha" and "rssavnabla alpha + log prehyd" terms contributions.

!     This part of code is common for "ldvercor=false" and "ldvercor=true"

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PSGRTL(JROF,JLEV)= ZGPHL(JROF,JLEV)&
       & +PALPH(JROF,JLEV)*PRTL(JROF,JLEV)&
       & +PALPHPLL(JROF,JLEV)*PRT(JROF,JLEV)  
      PSGRTM(JROF,JLEV)= ZGPHM(JROF,JLEV)&
       & +PALPH(JROF,JLEV)*PRTM(JROF,JLEV)&
       & +PALPHPLM(JROF,JLEV)*PRT(JROF,JLEV)  
    ENDDO
  ENDDO

!*    2.3 Calculation of the "mu_s Rd Ts" terms,
!         add them to (PSGRTL,PSGRTM) if "ldvercor=true".
!         "alpha" and "rssavnabla alpha + log prehyd" terms contributions.

  IF (LDVERCOR) THEN

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZVCRDMUSTSF=RD*PVCTSF(JROF,JLEV)*PVCMUSF(JROF,JLEV)
        ZVCRDMUSTSFL=RD*(&
         & PVCTSF(JROF,JLEV)*PVCMUSFL(JROF,JLEV) &
         & +PVCMUSF(JROF,JLEV)*PVCTSFL(JROF,JLEV))  
        ZVCRDMUSTSFM=RD*(&
         & PVCTSF(JROF,JLEV)*PVCMUSFM(JROF,JLEV) &
         & +PVCMUSF(JROF,JLEV)*PVCTSFM(JROF,JLEV))  
        PSGRTL(JROF,JLEV)= PSGRTL(JROF,JLEV)&
         & +PALPH(JROF,JLEV)*ZVCRDMUSTSFL&
         & +PALPHPLL(JROF,JLEV)*ZVCRDMUSTSF  
        PSGRTM(JROF,JLEV)= PSGRTM(JROF,JLEV)&
         & +PALPH(JROF,JLEV)*ZVCRDMUSTSFM&
         & +PALPHPLM(JROF,JLEV)*ZVCRDMUSTSF  
      ENDDO
    ENDDO

  ENDIF

ENDIF ! end case (ldnewgrp=true).

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPGRP_OLD',1,ZHOOK_HANDLE)
END SUBROUTINE GPGRP_OLD
