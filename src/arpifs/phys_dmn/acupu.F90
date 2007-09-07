!OPTIONS XOPT(NOEVAL)
SUBROUTINE ACUPU( KIDIA,KFDIA,KLON,KTDIA,KLEV,&
! ----------------------------------------------------------------------
! - INPUT  2D .
                &KNACT,&
                &PCP, PLHS, PLHV,&
                &PIPOI, PPOID, PQU,PTU,PUU,PVU,PUDAL, PUDOM,&
! - INPUT/OUTPUT  1D .
                &PSIGPC,&
! - INPUT/OUTPUT  2D .
                &PDQ, PQV,PQI,PQL,PQR,PQS,PQW,&
                &PT, PTW, PU,PV, PNEBE, POME, PSIGDE, &
                &PDIFCQ,PDIFCQL,PDIFCQI,PDIFCS, &
                &PFCCQL,PFCCQN,PFCSQL,PFCSQN, PSTRCU,PSTRCV,&
                &PFCQVNG,PFCQING,PFCQLNG,&
                &PFCQRNG,PFCQSNG,&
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
! PCP
! PLHS
! PLHV
! PIPOI     : g*dt/delta p
! PPOID     : delta p/g*dt
! PQU
! PTU
! PUU
! PVU
! PUDOM
! PUDAL
! 
! - 2D FLUXES (0:KLEV) .
! PDIFCQ
! PDIFCS
! PDIFCQI
! PDIFCQL
! PSTRCU
! PSTRCV
! PFCCQL
! PFCCQN
! PFCSQL
! PFCSQN
!
! ----------------------------------------------------------------------
! -   OUTPUT ARGUMENTS (I/O because initialized to zero in aplpar)
!     ----------------
! - 1D
! PSIGPC    : CONVECTIVE FRACTION OF THE PRECIPITATION FLUX
! ----------------------------------------------------------------------
! -   INPUT/OUTPUT ARGUMENTS (I/O because update here)
!     ----------------------
! - 2D (1:KLEV)
! PDQ ( en reserve)
! PQV
! PQI
! PQL
! PQR
! PQS
! PQW
! PT
! PTW
! PU
! PV
! PNEBE
! POME
! PSIGDE
! 
! - 2D FLUXES (0:KLEV)
! PFCQVNG
! PFCQING
! PFCQLNG
! PFCQRNG (for later use)
! PFCQSNG (for later use)
! ----------------------------------------------------------------------
!     Author.
!     -------
!     01-2006, L. Gerard 

!     Modifications.
!     --------------
! ----------------------------------------------------------------------

USE PARKIND1 , ONLY: JPIM, JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMPHY   , ONLY : LUDEN
USE YOMPHY0  , ONLY : GRRMINA
USE YOMPHY2  , ONLY : TSPHY

IMPLICIT NONE

! ----------------------------------------------------------------------
! SUBROUTINE ARGUMENTS
INTEGER(KIND=JPIM) ,INTENT(IN) :: KFDIA
INTEGER(KIND=JPIM) ,INTENT(IN) :: KIDIA
INTEGER(KIND=JPIM) ,INTENT(IN) :: KLEV
INTEGER(KIND=JPIM) ,INTENT(IN) :: KLON
INTEGER(KIND=JPIM) ,INTENT(IN) :: KTDIA
INTEGER(KIND=JPIM) ,INTENT(IN) :: KNACT(KLON,KLEV)

CHARACTER (LEN=5) :: CDLOCK

REAL(KIND=JPRB) ,INTENT(IN) :: PCP(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(IN) :: PLHS(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(IN) :: PLHV(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(IN) :: PIPOI(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(IN) :: PPOID(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(IN) :: PQU(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(IN) :: PTU(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(IN) :: PUU(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(IN) :: PVU(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(IN) :: PUDOM(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(IN) :: PUDAL(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PDIFCQ(KLON,0:KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PDIFCQI(KLON,0:KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PDIFCQL(KLON,0:KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PDIFCS(KLON,0:KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PSTRCU(KLON,0:KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PSTRCV(KLON,0:KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PFCCQL(KLON,0:KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PFCCQN(KLON,0:KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PFCSQL(KLON,0:KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PFCSQN(KLON,0:KLEV)
! - INPUT/OUTPUT  1D .
REAL(KIND=JPRB) ,INTENT(INOUT) :: PSIGPC(KLON)
! - INPUT/OUTPUT  2D .
REAL(KIND=JPRB) ,INTENT(INOUT) :: PDQ(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PQV(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PQI(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PQL(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PQR(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PQS(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PQW(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PT(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PTW(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PU(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PV(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PNEBE(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: POME(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PSIGDE(KLON,KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PFCQVNG(KLON,0:KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PFCQING(KLON,0:KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PFCQLNG(KLON,0:KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PFCQRNG(KLON,0:KLEV)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PFCQSNG(KLON,0:KLEV)

! ----------------------------------------------------------------------
! LOCALS
INTEGER (KIND=JPIM) :: JLEV, JLON
REAL(KIND=JPRB) :: ZISIGP(KLON)
REAL(KIND=JPRB)  :: ZEPS0,ZEPSNEB,ZFRCE,ZFRCO,&
           &        ZZNEBC, ZNEBC,ZNEBS, ZNEI,ZNEQ,&
           &        ZOKNEBC, ZOKNEBS, &
           &        ZQID, ZQLD, ZQIS, ZQLS, ZQISM, ZQLSM, ZQIU, ZQLU, &
           &        ZSIGS, ZSIGDE,ZZ,ZZ1,ZZ2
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
 
ZEPS0=1.E-12_JPRB
ZISIGP(:)=0.0_JPRB
ZEPSNEB=GRRMINA

! ------------------------------------------------------------------
!    II - CALCULATIONS

DO JLEV=KTDIA,KLEV
  DO JLON=KIDIA,KFDIA
 
! EVALUATION of the Mean Grid Box CONVECTIVE fraction of condensate
!         based on the ratio of  CONDENSATION  fluxes
! ZFRCO = Convective fraction of the condensate at each level
 
! clip detrainment fraction, keep unclipped value in ZSIGDE:
    ZSIGDE=PSIGDE(JLON,JLEV)
    ZZ=1.0_JPRB-PUDAL(JLON,JLEV)
    PSIGDE(JLON,JLEV)=MIN(PSIGDE(JLON,JLEV),ZZ)
! Final ZNEBC:
    ZNEBC=PSIGDE(JLON,JLEV)+PUDAL(JLON,JLEV)
    ZZ= MAX(0.0_JPRB, PFCCQL(JLON,JLEV)+PFCCQN(JLON,JLEV)&
                   & -PFCCQL(JLON,JLEV-1)-PFCCQN(JLON,JLEV-1))
    ZZ1=ZZ+MAX(0.0_JPRB, PFCSQL(JLON,JLEV)+PFCSQN(JLON,JLEV)&
                      & -PFCSQL(JLON,JLEV-1)-PFCSQN(JLON,JLEV-1))
   ! The convective fraction is reset to zero 
   ! also if ZNEBC is too small
    ZZ2=MAX(0.0_JPRB,SIGN(1.0_JPRB,ZZ1-ZEPS0))&
     & *MAX(0.0_JPRB,SIGN(1.0_JPRB,ZNEBC-GRRMINA))
    ZFRCO=ZZ2*ZZ/(ZZ1+(1.0_JPRB-ZZ2))
   ! To use afterwards:
    PSIGPC(JLON)= PSIGPC(JLON)+ZZ
    ZISIGP(JLON)=ZISIGP(JLON)+ZZ1
!--------------
 
!   -------------------------------------------------
!   PASS TO THE UPDRAUGHT ENVIRONMENT
!   -------------------------------------------------
 
! The updraught environment vertical velocity
! beware, pudom is (omega_u-omega_e)
    POME(JLON,JLEV)=POME(JLON,JLEV)&
                     & -PUDAL(JLON,JLEV)*PUDOM(JLON,JLEV)*TSPHY
    IF (LUDEN) THEN
! Unclipped  znebc for evaluation of updraught condensate
      ZZNEBC=ZSIGDE +PUDAL(JLON,JLEV)
      ZOKNEBC=MAX(0.0_JPRB,SIGN(1.0_JPRB,ZZNEBC-ZEPSNEB))
! Stratiform fraction:
      ZNEBS=PNEBE(JLON,JLEV)
      ZOKNEBS=MAX(0.0_JPRB,SIGN(1.0_JPRB,ZNEBS-ZEPSNEB))
! MGB Pure stratiform condensates
      ZQLSM=ZOKNEBS*(1.0-ZFRCO)*PQL(JLON,JLEV)
      ZQISM=ZOKNEBS*(1.0-ZFRCO)*PQI(JLON,JLEV)
! Updraught intensive condensates
      ZQLU=ZOKNEBC*ZFRCO*PQL(JLON,JLEV)/(MAX(ZZNEBC,ZEPSNEB))&
          & + ZQLSM
      ZQIU=ZOKNEBC*ZFRCO*PQI(JLON,JLEV)/(MAX(ZZNEBC,ZEPSNEB))&
          & + ZQISM
! Stratiform intensive condensates::
      ZQLS=ZQLSM/MAX(ZNEBS, ZEPSNEB)
      ZQIS=ZQISM/MAX(ZNEBS, ZEPSNEB)
! Purely stratiform cloud fraction:
      ZSIGS=ZNEBS*(1.0_JPRB-ZNEBC)
! Intensive Detrained condensates:
      ZZ=ZSIGDE/MAX(ZEPSNEB,PSIGDE(JLON,JLEV))
      ZQLD=ZQLU*ZZ
      ZQID=ZQIU*ZZ
! Compute the convective fraction on the environment
      ZFRCE=PSIGDE(JLON,JLEV)*(ZQLD+ZQID-ZQLSM-ZQISM)
      ZZ=MAX(0.0_JPRB,SIGN(1.0_JPRB,ZFRCE-ZEPS0))
      ZFRCE=ZZ*ZFRCE/&
       &    MAX(ZEPS0,(ZFRCE+(1.0_JPRB-PUDAL(JLON,JLEV))*(ZQLSM+ZQISM)))

! Compute Equivalent cloud fraction
      PNEBE(JLON,JLEV)=PSIGDE(JLON,JLEV)+(1.0_JPRB-ZFRCE)*ZSIGS
 
! BRING INTERNAL STATE TO 1-PUDAL
 
      ZZ=1.0_JPRB/(1.0_JPRB-PUDAL(JLON,JLEV))
   ! Water
      PQI(JLON,JLEV)=ZZ* &
               & (PQI(JLON,JLEV)-PUDAL(JLON,JLEV)*ZQIU)
      PQL(JLON,JLEV)=ZZ* &
               & (PQL(JLON,JLEV)-PUDAL(JLON,JLEV)*ZQLU)
      PQV(JLON,JLEV)=ZZ* &
               & (PQV(JLON,JLEV)-PUDAL(JLON,JLEV)*PQU(JLON,JLEV))
   ! Temperature
      PT(JLON,JLEV)=ZZ* &
               & (PT(JLON,JLEV)-PUDAL(JLON,JLEV)*PTU(JLON,JLEV))
   ! Momentum
      PU(JLON,JLEV)=ZZ* &
               & (PU(JLON,JLEV)-PUDAL(JLON,JLEV)*PUU(JLON,JLEV))
      PV(JLON,JLEV)=ZZ* &
               & (PV(JLON,JLEV)-PUDAL(JLON,JLEV)*PVU(JLON,JLEV))
 
! RE-COMPUTE PTW, PQW, PDQ
! (but it seems difficult to simply interpolate this kind of things...)

! CONCENTRATE ALL FLUXES OVER THE SMALLER AREA 
! (because must be combine to components over sigma_e
!  then total rediluted over whole area)
      PDIFCS(JLON,JLEV)=PDIFCS(JLON,JLEV)*ZZ
      PDIFCQ(JLON,JLEV)=PDIFCQ(JLON,JLEV)*ZZ
      PDIFCQL(JLON,JLEV)=PDIFCQL(JLON,JLEV)*ZZ
      PDIFCQI(JLON,JLEV)=PDIFCQI(JLON,JLEV)*ZZ
      PSTRCU(JLON,JLEV)=PSTRCU(JLON,JLEV)*ZZ
      PSTRCV(JLON,JLEV)=PSTRCV(JLON,JLEV)*ZZ
      PFCCQL(JLON,JLEV)=PFCCQL(JLON,JLEV)*ZZ
      PFCCQN(JLON,JLEV)=PFCCQN(JLON,JLEV)*ZZ
      PFCSQL(JLON,JLEV)=PFCSQL(JLON,JLEV)*ZZ
      PFCSQN(JLON,JLEV)=PFCSQN(JLON,JLEV)*ZZ
      PFCQVNG(JLON,JLEV)=PFCQVNG(JLON,JLEV)*ZZ
      PFCQLNG(JLON,JLEV)=PFCQLNG(JLON,JLEV)*ZZ
      PFCQING(JLON,JLEV)=PFCQING(JLON,JLEV)*ZZ
      PFCQRNG(JLON,JLEV)=PFCQRNG(JLON,JLEV)*ZZ
      PFCQSNG(JLON,JLEV)=PFCQSNG(JLON,JLEV)*ZZ

    ELSE ! normal case
 
!    COMPUTE REDUCED CLOUD FRACTIONS 
!    -------------------------------
! such that their sum is the (updated) total cloudiness
!--------------
! nc+ns
      ZZ1=ZNEBC+PNEBE(JLON,JLEV)
! n_tot=nc+ns-nc*ns
      ZZ2=ZZ1-ZNEBC*PNEBE(JLON,JLEV)
      ZZ=MAX(0.0_JPRB,SIGN(1.0_JPRB,ZZ1-GRRMINA))
! nc'=nc*(nc+ns)/ntot  or zero if (nc+ns)<1E-5
      ZNEBC=ZZ*ZNEBC*ZZ2/(ZZ1+(1.0_JPRB-ZZ))
! ns'=ns*(nc+ns)/ntot  or zero if (nc+ns)<1E-5
      PNEBE(JLON,JLEV)=ZZ*PNEBE(JLON,JLEV)*ZZ2/(ZZ1+(1.0_JPRB-ZZ))
 
!--------------
 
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
      PNEBE(JLON,JLEV)=ZNEQ + ZZ1*ZZ2*(ZZ*ZZ+ZFRCO*ZFRCO)/MAX(0.0_JPRB,ZNEI)

    ENDIF ! LUDEN

  ENDDO
ENDDO
DO JLON=KIDIA, KFDIA
!Now we put in Psigpc  the convective fraction of the precipitation
! diagnosed as  the vert. integrated conv cond/ vert. int. cond tot
  ZZ2=MAX(0.0_JPRB,SIGN(1.0_JPRB,ZISIGP(JLON)-ZEPS0))
  PSIGPC(JLON)=ZZ2*PSIGPC(JLON)/(ZISIGP(JLON)+(1.0_JPRB-ZZ2))
ENDDO

IF (LHOOK) CALL DR_HOOK('ACUPU',1,ZHOOK_HANDLE)
END SUBROUTINE ACUPU
