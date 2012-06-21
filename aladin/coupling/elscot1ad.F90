SUBROUTINE ELSCOT1AD(PGM,PALFA,&
 &PUT1,PVT1,PTT1,PQT1,PLT1,PIT1,PSPD1,PSVD1,PSVT1,PSPT1)

!**** *ELSCOT1AD* - Adjoint of the Coupling and Doubly-periodicisation
!                   on time level t1

!     Purpose : compute adresses of XT3 in  GT3 (meant to be the sensitivity
!     -------   to the external forcing solution in the Davies formulation)
!               initialize GT3
!               Relaxation and  doubly-periodicisation on time-level t1

!** Interface :
!   ----------
!              *CALL* *ELSCOT1AD(....)
!              Explicit arguments :
!              -------------------
!              ICST
!                          Below, sensitivities to ...
!              PGT1      : gridpoint array time t1 (generic)
!              PUT1      : zonal wind time t1
!              PVT1      : meridional wind time t1
!              PTT1      : temperature time t1
!              PQT1      : humidity time t1
!              PLT1      : liquid water time t1
!              PIT1      : ice          time t1
!              PSPD1     : pressure deparure   (nh dyn) time t1
!              PSVD1     : vertical divergence (nh dyn) time t1
!              PSVT1     : passive scalars time t1
!              PSPT1     : surface pressure time t1
!          Implicit arguments :  Plenty : dimensions, I/O control, scan
!          -------------------   control, etc
!     Method.
!     ------
!     Externals.
!     ---------
!            SC2CGAP : Compute adresses  for UT3 ... SPT3
!            ESC2RAD   : Put GT3 into large scale fields sensitivities
!            ESRLXT1AD : Relaxation and Doubly-periodicisation adjoined
!     Reference.
!     ---------
!     Gustafsson et al.: "Sensitivity of forecast errors to initial and
!                         lateral boundary conditions"
!     in Tellus, vol. 50A, pp 167-185, 1998
!     Author.
!     ------
!        C. Fischer   *CNRM/GMAP*    METEO-FRANCE

!     Modifications.
!     -------------
!        Original : 98-11-19
!                   after elscot1 from cycle AL09
!        Claude Fischer 99-08-02  modified esc2rad (according ryad)
!        G. Radnoti   01-04-18 : make sure coupling with zeros in iter step
!        R. El Khatib : 01-08-07 Pruning options
!        J .Vivoda  03-2002    PC schemes for NH dynamics (LPC_XXXX keys)
!        P.Smolikova 02-09-30 : interface to SC2CGAP for d4 in NH
!        P. Termonia 03-04-03 : implement Radnoti's new coupling design
!	 R.Brozkova 03-05-16 : coupling of the grid-point UA arrays
!----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LRUBC   ,LCANARI   ,LNHDYN   ,&
             &LPC_OLD  ,LPC_NOTR
USE YOMDYN   , ONLY : NCURRENT_ITER
USE YEMCT0   , ONLY : NECOAD
USE YOMDIM   , ONLY : NDLON    ,NFLEVG   ,NFPASS   ,NPROMA, NFGPUA
USE YEMDIM   , ONLY : NG3D3    ,NG2D3    ,NGALEF
USE YOMMP    , ONLY : MYSETB   ,NONL     ,NPTRFLOFF
USE YOMGEM   , ONLY : VBH      ,VAH      ,VDELB    ,VC
USE YEMGT3B  , ONLY : NEDLST

!----------------------------------------------------------------------

IMPLICIT NONE


! * DUMMY:
REAL_B :: PUT1(NEDLST,NFLEVG)
REAL_B :: PVT1(NEDLST,NFLEVG)
REAL_B :: PTT1(NEDLST,NFLEVG)
REAL_B :: PQT1(NEDLST,NFLEVG)
REAL_B :: PLT1(NEDLST,NFLEVG)
REAL_B :: PIT1(NEDLST,NFLEVG)
REAL_B :: PSPD1(NEDLST,NFLEVG)
REAL_B :: PSVD1(NEDLST,NFLEVG)
REAL_B :: PSVT1(NEDLST,NFLEVG,NFPASS)
REAL_B :: PSPT1(NEDLST)
REAL_B :: PGM(NEDLST)
REAL_B :: PALFA(NEDLST,NGALEF)

!----------------------------------------------------------------------
! * LOCAL REAL ARRAYS:
REAL_B :: ZGT3 (NEDLST,NG3D3*NFLEVG+NFGPUA+NG2D3)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IAT3, IEND, IEVT3, IFIELDS, IFLDSFLT,&
             &IHVT3, IHVT3L, IHVT3M, IIT3, IIT3L, &
             &IIT3M, ILT3, ILT3L, ILT3M, INUL, IO3T3, IO3T3L, &
             &IO3T3M, IQT3, IQT3L, IQT3M, ISPD3, ISPD3L, &
             &ISPD3M, ISPT3, ISPT3L, ISPT3M, IST, ISVD3, &
             &ISVD3L, ISVD3M, ISVT3, ISVT3L, ISVT3M, &
             &ITIMLEV, ITT3, ITT3L, ITT3M, IUT3, IUT3L, &
             &IVIDT3, IVORT3, IVT3, IVT3L

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LLDER, LLGP

!-----------------------------------------------------------------------
!*     1. MISCELLANOUS INITIALIZATION
!         ---------------------------

ZGT3(:,:) = _ZERO_

!------------------------------------------------------------------------
!*     2. COMPUTE ADRESSES
!        ----------------
LLDER = .TRUE.
IF (LCANARI)THEN
  ILT3 = 1
  IIT3 = 1
  ISPD3 = 1
  ISVD3 = 1
  ISVT3 = 1
  ISPT3 = 1
  IVIDT3 = 1
  IUT3L = 1
  IVT3L = 1
  ITT3L = 1
  ITT3M = 1
  ISPD3L = 1
  ISPD3M = 1
  ISPT3L = 1
  ISPT3M = 1
ENDIF

CALL SC2CGAP(IVORT3,IVIDT3,IUT3,IVT3,IUT3L,IVT3L,&
 &IHVT3,ITT3,IQT3,IO3T3,ILT3,IIT3,ISPD3,ISVD3,IHVT3L,ITT3L,&
 &IQT3L,IO3T3L,ILT3L,IIT3L,ISPD3L,ISVD3L,IHVT3M,ITT3M,&
 &IQT3M,IO3T3M,ILT3M,IIT3M,ISPD3M,ISVD3M,ISVT3,ISVT3L,&
 &ISVT3M,ISPT3,ISPT3L,ISPT3M,IEVT3,IAT3,INUL,INUL,INUL,&
 &IFIELDS,IFLDSFLT,LLDER,.FALSE.,.FALSE.,1,NFLEVG,&
 &INUL,INUL,INUL,INUL)

IFIELDS = IFIELDS + NFGPUA
!-----------------------------------------------------------------------
!*     4. RELAXATION AND DOUBLY PERIODICISATION - ADJOINED
!        -------------------------------------------------

!          4.1  INTERFACE TO GLOBAL RELAXATION COEFFICIENT ARRAY
!               --------------------------------------------------

!          4.2  RELAXATION
!               ----------
IST =1
IEND=NEDLST
IF (LRUBC) THEN
  WRITE(NULOUT,*) ' LRUBC = TRUE  IS NOT ',&
   &'IMPLEMENTED - WE STOP THE MESS HERE !'
  CALL ABOR1('ELSCOT1AD: UNDEFINED CONFIGURATION')
ENDIF
CALL ESRLXT1AD(NEDLST,IST,IEND,NFLEVG,NGALEF &
 &,PALFA,PGM &
 &,ZGT3(1,IUT3),ZGT3(1,IVT3),ZGT3(1,ITT3),ZGT3(1,IQT3)&
 &,ZGT3(1,ILT3),ZGT3(1,IIT3),ZGT3(1,ISPD3),ZGT3(1,ISVD3)&
 &,ZGT3(1,ISVT3),ZGT3(1,ISPT3),ZGT3(1,IVIDT3),ZGT3(1,IUT3L)&
 &,ZGT3(1,IVT3L),ZGT3(1,ITT3L),ZGT3(1,ITT3M),ZGT3(1,ISPD3L)&
 &,ZGT3(1,ISPD3M),ZGT3(1,ISPT3L),ZGT3(1,ISPT3M)&
 &,PUT1,PVT1,PTT1,PQT1,PLT1,PIT1,PSPD1,PSVD1,PSVT1,PSPT1)

!-----------------------------------------------------------------------
!*     3. COPY INTO GT3
!        --------------
IF (NCURRENT_ITER>0.AND.((LPC_OLD.AND.LNHDYN).OR.LPC_NOTR)) THEN
  ZGT3=_ZERO_
ENDIF
IF (NECOAD == -1) THEN
  ITIMLEV=1
  LLGP=.TRUE.
  CALL ESC2RAD(ITIMLEV,LLGP,IFIELDS,ZGT3,NEDLST)
ENDIF


!---------------------------------------------------------------

RETURN
END SUBROUTINE ELSCOT1AD
