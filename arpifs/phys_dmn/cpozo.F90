!OPTIONS XOPT(NOEVAL)
SUBROUTINE CPOZO ( KPROMA, KSTART , KPROF, KFLEV, PDT,&
 &PFCHOZ, POZONE1, PRDELP )

!**** *CPOZO*  ACTION DES PROCESSUS PHOTOCHIMIQUES SUR L'OZONE
!              INTERFACE AVEC LES PARAMETRISATIONS PHYSIQUES  (IALPP)

!     But.   AJOUT DES TENDANCES DE L EFFET DIRECT DES PARAMETRISATIONS
!     ----   SUR LE RAPPORT DE MELANGE MASSIQUE D'OZONE

!**   Interface.
!     ----------
!        *CALL* *CPOZO ( KPROMA, KSTART , KPROF, KFLEV, PDT,
!    W                   PFCHOZ, POZONE1, PRDELP )

!        Arguments explicites :
!        ----------------------

!       KPROMA : DIMENSION HORIZONTALE                          (input)
!       KSTART a
!       KPROF : BORNE HORIZONTALE DES CALCULS                   (input)
!       KFLEV : DIMENSION ET BORNE VERTICALE                    (input)
!       PDT : PAS DE TEMPS EFFECTIF                             (input)
!       PFCHOZ (KPROMA,0:KFLEV) : FLUX D'OZONE
!               DUE AUX PARAMETRISATIONS                        (input)
!       PRDELP (KPROM,FLEV): 1./EPAISSEUR DES COUCHES           (input)
!       POZONE1 (KPROMA,KFLEV) : RAPPORT DE MELANGE D'OZONE     (output)

!        Arguments implicites :
!        ----------------------
!       UNITE NULOUT (/YOMLUN/)
!       CONSTANTES UNIVERSELLES, COMMON /YOMCST/
!       INDICATEURS LOGIQUES, COMMON /YOMPHY/: NDPSFI
!       Appele par / Called by CPG.

!     Methode.
!     --------
!      Calcul des tendances a partir des flux.

!     Reference.
!    -----------

!     Auteur.
!    --------
!         A. Lasserre-Bigorry

!     Modifications :
!    ----------------
!         Original : 91-04-15

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST   , ONLY : RG


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART

!     DUMMY REAL SCALARS
REAL_B :: PDT



REAL_B :: PFCHOZ(KPROMA,0:KFLEV), PRDELP(KPROMA,KFLEV)
REAL_B :: POZONE1(KPROMA,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZTENDOZ


!*
!     ------------------------------------------------------------------
!     1.- CALCUL DE L EFFET DIRECT
!     -----------------------------

DO JLEV = 1, KFLEV
  DO JROF = KSTART, KPROF
!     CALCUL DES TENDANCES
    ZTENDOZ = RG*PRDELP(JROF,JLEV)*(&
     &(PFCHOZ(JROF,JLEV-1) - PFCHOZ(JROF,JLEV))&
     &)
    POZONE1(JROF,JLEV) = POZONE1(JROF,JLEV) + PDT*ZTENDOZ
  ENDDO
ENDDO

RETURN
END SUBROUTINE CPOZO
