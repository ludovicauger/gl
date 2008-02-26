!OPTIONS XOPT(NOEVAL)
SUBROUTINE ACUPU( KIDIA,KFDIA,KLON,KTDIA,KLEV,&
! ----------------------------------------------------------------------
! - INPUT  2D .
                &PSIGDE, PUDAL,&
                &PFCCQL,PFCCQN,PFCSQL,PFCSQN, &
! - OUTPUT  1D .
                &PSIGP, PSIGPC,&
! - OUTPUT  2D .
                &PUNEBH,&
! - INPUT/OUTPUT  2D .
                &PNEBE,&
! - LOCK ARGUMENTS .
                &CDLOCK)
! **** *ACUPU * - UPDATE INTERNAL STATE AFTER UPDRAUGHT
! **   Interface.
!      ----------
! *CALL* *ACUPU*
! ----------------------------------------------------------------------
! - INPUT ARGUMENTS
! -------------------

! - DIMENSIONING PARAMETERS FOR PHYSICS

! KIDIA      : INDICE DE DEPART DES BOUCLES VECTORISEES SUR L'HORIZONT..
! KFDIA      : INDICE DE FIN DES BOUCLES VECTORISEES SUR L'HORIZONTALE.
! KLON       : DIMENSION HORIZONTALE DES TABLEAUX.
! KTDIA      : INDICE DE DEPART DES BOUCLES VERTICALES (NIVEL DU SOMMET
!            : DU NUAGE).
! KLEV       : DIMENSION VERTICALE DES TABLEAUX "FULL LEVEL".


! - PHYSICAL VARIABLES

! - 2D (1:KLEV) .
! PSIGDE
! PUDAL
! 
! - 2D FLUXES (0:KLEV) .
! PFCCQL
! PFCCQN
! PFCSQL
! PFCSQN
!
! ----------------------------------------------------------------------
! -   OUTPUT ARGUMENTS (I/O because initialized to zero in aplpar)
!     ----------------
! - 1D
! PSIGP     : PRECIPITATION MESH FRACTION
! PSIGPC    : CONVECTIVE FRACTION OF THE PRECIPITATION FLUX
! - 2D
! PUNEBH : pseudo-historic convective cloud fraction
! ----------------------------------------------------------------------
! -   INPUT/OUTPUT ARGUMENTS (I/O because update here)
!     ----------------------
! - 2D (1:KLEV)
! PNEBE  : input=strat cloud fraction, output=equiv cloud fraction.
! 
! - 2D FLUXES (0:KLEV)
! ----------------------------------------------------------------------
!     Author.
!     -------
!     01-2007, L. Gerard 

!     Modifications.
!     --------------
!     04-2007, L. Gerard 
!     A.Bogatchev : 26-Oct-2007 removing of severe breaks of coding rools
! ----------------------------------------------------------------------

USE PARKIND1 , ONLY: JPIM, JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMPHY0  , ONLY : GRRMINA

IMPLICIT NONE

! ----------------------------------------------------------------------
! SUBROUTINE ARGUMENTS
INTEGER(KIND=JPIM),INTENT(IN) :: KFDIA
INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA
INTEGER(KIND=JPIM),INTENT(IN) :: KLEV
INTEGER(KIND=JPIM),INTENT(IN) :: KLON
INTEGER(KIND=JPIM),INTENT(IN) :: KTDIA

CHARACTER (LEN=5),INTENT(IN) :: CDLOCK

REAL(KIND=JPRB) ,INTENT(IN) :: PSIGDE(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(IN) :: PUDAL(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(IN) :: PFCCQL(KLON,0:KLEV)
REAL(KIND=JPRB) ,INTENT(IN) :: PFCCQN(KLON,0:KLEV)
REAL(KIND=JPRB) ,INTENT(IN) :: PFCSQL(KLON,0:KLEV)
REAL(KIND=JPRB) ,INTENT(IN) :: PFCSQN(KLON,0:KLEV)
! - OUTPUT  1D .
REAL(KIND=JPRB) ,INTENT(OUT) :: PSIGP(KLON)
REAL(KIND=JPRB) ,INTENT(OUT) :: PSIGPC(KLON)
! - OUTPUT  2D .
REAL(KIND=JPRB) ,INTENT(OUT) :: PUNEBH(KLON,KLEV)
! - INPUT/OUTPUT  2D .
REAL(KIND=JPRB) ,INTENT(INOUT) :: PNEBE(KLON,KLEV)

! ----------------------------------------------------------------------
! LOCALS
INTEGER (KIND=JPIM) :: JLEV, JLON
REAL (KIND=JPRB) :: ZPX(KLON)
REAL(KIND=JPRB)  :: ZADE, ZEPS0,ZEPS1, ZEPSNEB,ZFRCE,ZFRCO,ZFRST,&
           &        ZZNEBC, ZNEBC,ZNEBS, ZNEI,ZNEQ,&
           &        ZOKNEBC, ZOKNEBS, &
           &        ZQISM, ZQLSM, &
           &        ZQIU, ZQLU, ZSIGE, ZSIGS, ZSIGDE,ZZ,ZZ1,ZZ2
 REAL(KIND=JPRB) :: ZHOOK_HANDLE
! ----------------------------------------------------------------------
#include "abor1.intfb.h"
! ----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ACUPU',0,ZHOOK_HANDLE)

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'ACUPU') THEN
  WRITE(0,*) 'CDLOCK=',CDLOCK
  CALL ABOR1('ACUPU BAD NUMBER OF ARGUMENTS!')
ENDIF
! *
! ------------------------------------------------------------------
!     I - INITIALISATIONS
!
ZEPS0=1.E-12_JPRB
ZEPS1=1.E-10_JPRB
ZEPSNEB=GRRMINA

! ------------------------------------------------------------------
!    II - CALCULATIONS

ZPX=0.0_JPRB
PSIGP(KIDIA:KFDIA)=1.0_JPRB
DO JLEV=KTDIA,KLEV
 DO JLON=KIDIA,KFDIA
!
! EVALUATION of the Mean Grid Box CONVECTIVE fraction of condensate
!         based on the ratio of  CONDENSATION  fluxes
! ZFRCO = Convective fraction of the condensate at each level
!
! clip detrainment fraction, into ZSIGDE:
   ZZ=1.0_JPRB-PUDAL(JLON,JLEV)
! MIN UD ENVT over vertical
   PSIGP(JLON)=MIN(PSIGP(JLON),ZZ)
   ZSIGDE=MIN(PSIGDE(JLON,JLEV),ZZ)
! Final ZNEBC:
   ZNEBC=ZSIGDE+PUDAL(JLON,JLEV)
!  PUNEBH(JLON,JLEV)=ZNEBC
!  pseudo-historic variable will contain detrainment fraction only.
!  updraught fraction is added after advection (next time step).
   PUNEBH(JLON,JLEV)=ZSIGDE
   ZZ= MAX(0.0_JPRB, PFCCQL(JLON,JLEV)+PFCCQN(JLON,JLEV))
   ZZ1=ZZ+MAX(0.0_JPRB, PFCSQL(JLON,JLEV)+PFCSQN(JLON,JLEV))
   ! The convective fraction is reset to zero 
   ! also if ZNEBC is too small
   ZZ2=MAX(0.0_JPRB,SIGN(1.0_JPRB,ZZ1-ZEPS0))&
         & *MAX(0.0_JPRB,SIGN(1.0_JPRB,ZNEBC-GRRMINA))
   ZFRCO=ZZ2*ZZ/(ZZ1+(1.0_JPRB-ZZ2))
!
!
!    COMPUTE REDUCED CLOUD FRACTIONS 
!    -------------------------------
! such that their sum is the (updated) total cloudiness
!--------------
! nc+ns
      ZZ1=ZNEBC+PNEBE(JLON,JLEV)
! n_tot=nc+ns-nc*ns
      ZZ2=ZZ1-ZNEBC*PNEBE(JLON,JLEV)
! STORE THE MAXIMUM CLOUD and MIN ud envt OVER VERTICAL
      ZPX(JLON)=MAX(ZPX(JLON),ZZ2)
!
      ZZ=MAX(0.0_JPRB,SIGN(1.0_JPRB,ZZ1-GRRMINA))
! nc'=nc*ntot/(nc+ns)  or zero if (nc+ns)<1E-5
      ZNEBC=ZZ*ZNEBC*ZZ2/(ZZ1+(1.0_JPRB-ZZ))
! ns'=ns*ntot/(nc+ns)  or zero if (nc+ns)<1E-5
      PNEBE(JLON,JLEV)=ZZ*PNEBE(JLON,JLEV)*ZZ2/(ZZ1+(1.0_JPRB-ZZ))
!
!--------------
!
! ne: equivalent cloud fraction for microphysics
!                (based on nc', ns' and zfrco)
!          1/ne= (1-ZFRCO)^2/ns' + ZFRCO^2/nc'
! if n's or n'c too small, use the bigger of them
      ZZ1=MAX(0.0_JPRB,SIGN(1.0_JPRB,PNEBE(JLON,JLEV)-GRRMINA))
      ZZ2=MAX(0.0_JPRB,SIGN(1.0_JPRB,ZNEBC-GRRMINA))
! case when ns' or nc' or both are too small: the smaller one or zero
      ZNEQ=ZZ1*(1.0_JPRB-ZZ2)*PNEBE(JLON,JLEV)&
          &+ZZ2*(1.0_JPRB-ZZ1)*ZNEBC
! case when both nc' and ns' are big enough: combine them
      ZZ=(1.0_JPRB-ZFRCO)
! 1/ne is then (if zz1=0=zz2)
      ZNEI= ZZ*ZZ/(PNEBE(JLON,JLEV)+(1.0_JPRB-ZZ1))&
          &+ZFRCO*ZFRCO/(ZNEBC+(1.0_JPRB-ZZ2)) 
!   \--> this must be greater than 1 !
! Put the result ne (equiv cloud fraction) in PNEBE
      PNEBE(JLON,JLEV)=ZNEQ + ZZ1*ZZ2/MAX(0.0_JPRB,ZNEI)
 ENDDO
ENDDO
DO JLON=KIDIA, KFDIA
   ZZ= MAX(0.0_JPRB, PFCCQL(JLON,KLEV)+PFCCQN(JLON,KLEV))
   ZZ1=ZZ+MAX(0.0_JPRB, PFCSQL(JLON,KLEV)+PFCSQN(JLON,KLEV))
   ZZ2=MAX(0.0_JPRB,SIGN(1.0_JPRB,ZZ1-ZEPS0))
   PSIGPC(JLON)=ZZ2*ZZ/(MAX(ZZ1,ZEPS0))
! Precipitation area available for dd:
   PSIGP(JLON)=MIN(PSIGP(JLON), ZPX(JLON))
ENDDO


IF (LHOOK) CALL DR_HOOK('ACUPU',1,ZHOOK_HANDLE)
END SUBROUTINE ACUPU
