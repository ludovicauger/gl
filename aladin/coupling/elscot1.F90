SUBROUTINE ELSCOT1 (KGL,PGM,POROG,PALFA,&
 &PUT1,PVT1,PTT1,PQT1,PO3T1,PLT1,PIT1,PSPD1,PSVD1,PSVT1,PSPT1)

!**** *ELSCOT1* - Coupling and Doubly-periodicisation on time level t1

!     Purpose : compute adresses of XT3 in  GT3
!     -------   initialize GT3
!               Relaxation and  doubly-periodicisation on time-level t1

!** Interface :
!   ----------
!              *CALL* *ELSCOT1(....)
!              Explicit arguments :
!              -------------------
!              KGL  - first y dimension in packets (input)
!              ICST
!              PGT1      : gridpoint array time t1 (generic)
!              PUT1      : zonal wind time t1
!              PVT1      : meridional wind time t1
!              PTT1      : temperature time t1
!              PQT1      : humidity time t1
!              PO3T1     : thermodynamical ozone time t1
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
!            ESC2R   : Put large scale fields into GT3
!            ESRLXT1 : Relaxation and Doubly-periodicisation
!     Reference.
!     ---------
!     Documentation of ARPEGE/ALADIN
!     Author.
!     ------
!        G. Radnoti   *CNRM/GMAP*    METEO-FRANCE
!         /Entirely following the structure in ELSCO by V.D. and A.J./
!     Modifications.
!     -------------
!        Original : 94-01-13
!        95-02-10 : R. Bubnova: new variables
!        Modified : 95-06-03  F90-LD
!        Modified : 96-06-11  L.D. ->AL06
!        Modified 98-06-15 : P. Le Moigne (AL09, add pointers for ozone)
!        Modified 98-12-02: C. Fischer - test the call to ESC2R for TL model
!        R. El Khatib 99-04-07 : modified ESC2R
!        Modified : 01-03-15 M. Szczech thermodynamical O3
!        G. Radnoti   01-04-18 : make sure coupling with zeros in iter step
!        J .Vivoda  03-2002    PC schemes for NH dynamics (LPC_XXXX keys)
!        R. El Khatib : 01-08-07 Pruning options
!----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LRUBC    ,LCANARI  ,NCONF    ,LNHDYN   ,&
            &LPC_OLD  ,LPC_NOTR
USE YOMDYN   , ONLY : NCURRENT_ITER
USE YEMCT0   , ONLY : NECOTL
USE YOMDIM   , ONLY : NDLON    ,NFLEVG   ,NFPASS   ,NPROMA
USE YEMDIM   , ONLY : NG3D3    ,NG2D3    ,NGALEF
USE YOMMP    , ONLY : MYSETB   ,NONL     ,NPTRFLOFF
USE YOMGEM   , ONLY : VBH      ,VAH      ,VDELB    ,VC


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KGL




REAL_B :: PUT1(NDLON,NFLEVG)
REAL_B :: PVT1(NDLON,NFLEVG)
REAL_B :: PTT1(NDLON,NFLEVG)
REAL_B :: PQT1(NDLON,NFLEVG)
REAL_B :: PO3T1(NDLON,NFLEVG)
REAL_B :: PLT1(NDLON,NFLEVG)
REAL_B :: PIT1(NDLON,NFLEVG)
REAL_B :: PSPD1(NDLON,NFLEVG)
REAL_B :: PSVD1(NDLON,NFLEVG)
REAL_B :: PSVT1(NDLON,NFLEVG,NFPASS)
REAL_B :: PSPT1(NDLON)
REAL_B :: PGM(NDLON)
REAL_B :: POROG(NDLON)
REAL_B :: PALFA(NDLON,NGALEF)


REAL_B :: ZGT3 (NDLON,NG3D3*NFLEVG+NG2D3)

REAL_B :: ZALPH(NDLON,NFLEVG),          ZLNPR(NDLON,NFLEVG)
REAL_B :: ZPREH(NDLON,0:NFLEVG)
REAL_B :: ZCP(NDLON,NFLEVG), ZR(NDLON,NFLEVG), ZKAP(NDLON,NFLEVG)
REAL_B :: ZPHI(NDLON,0:NFLEVG),         ZDUM(NDLON,NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAT3, IEND, IEVT3, IFIELDS, IFIN, IFLDSFLT,&
             &IGPTSK, IHVT3, IHVT3L, IHVT3M, IIT3, IIT3L, &
             &IIT3M, ILT3, ILT3L, ILT3M, INUL, IO3T3, IO3T3L, &
             &IO3T3M, IQT3, IQT3L, IQT3M, ISPD3, ISPD3L, &
             &ISPD3M, ISPT3, ISPT3L, ISPT3M, IST, ISVD3, &
             &ISVD3L, ISVD3M, ISVT3, ISVT3L, ISVT3M, ITASK, &
             &ITIMLEV, ITT3, ITT3L, ITT3M, IUT3, IUT3L, &
             &IVIDT3, IVORT3, IVT3, IVT3L

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLDER, LLGP, LLNO_TIME_INTER

!-----------------------------------------------------------------------

IFIELDS=NG3D3*NFLEVG+NG2D3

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

!*Les lignes dans l'ancien appel de SC2CGAP depassaient les 72 caracteres
!*Ca passaient a la compilation car il n'y a pas d'interface pour sc2cgap
!*mais a l'execution le nombre d'arguments a l'appel etait moins que 48 !

CALL SC2CGAP(IVORT3,IVIDT3,IUT3,IVT3,IUT3L,IVT3L,&
 &IHVT3,ITT3,IQT3,IO3T3,ILT3,IIT3,ISPD3,ISVD3,IHVT3L,ITT3L,&
 &IQT3L,IO3T3L,ILT3L,IIT3L,ISPD3L,ISVD3L,IHVT3M,ITT3M,&
 &IQT3M,IO3T3M,ILT3M,IIT3M,ISPD3M,ISVD3M,ISVT3,ISVT3L,&
 &ISVT3M,ISPT3,ISPT3L,ISPT3M,IEVT3,IAT3,INUL,INUL,INUL,&
 &IFIELDS,IFLDSFLT,LLDER,.FALSE.,.FALSE.,1,NFLEVG)
!-----------------------------------------------------------------------
!*     3. INITIALIZE GT3
!        --------------

ITIMLEV=1
LLNO_TIME_INTER=(NECOTL /= -1).AND.(NCONF == 401.OR.&
 &NCONF == 501.OR.NCONF == 601)

IF (.NOT.LLNO_TIME_INTER) THEN
  LLGP=.TRUE.
  CALL ESC2R(ITIMLEV,LLGP,KGL,IFIELDS,ZGT3,NDLON)
ENDIF
IF (NCURRENT_ITER>0.AND.((LPC_OLD.AND.LNHDYN).OR.LPC_NOTR))THEN
  ZGT3=_ZERO_
ENDIF
!-----------------------------------------------------------------------
!*     4. RELAXATION AND DOUBLY PERIODICISATION
!        -------------------------------------

!          4.1  INTERFACE TO GLOBAL RELAXATION COEFFICIENT ARRAY
!               --------------------------------------------------

!          4.2  RELAXATION
!               ----------
IST =1
IEND=NONL(NPTRFLOFF+KGL,MYSETB)
CALL ESRLXT1(NDLON,IST,IEND,NFLEVG,NGALEF &
 &,PALFA,PGM &
 &,ZGT3(1,IUT3),ZGT3(1,IVT3),ZGT3(1,ITT3),ZGT3(1,IQT3),ZGT3(1,IO3T3)&
 &,ZGT3(1,ILT3),ZGT3(1,IIT3),ZGT3(1,ISPD3),ZGT3(1,ISVD3)&
 &,ZGT3(1,ISVT3),ZGT3(1,ISPT3),ZGT3(1,IVIDT3),ZGT3(1,IUT3L)&
 &,ZGT3(1,IVT3L),ZGT3(1,ITT3L),ZGT3(1,ITT3M),ZGT3(1,ISPD3L)&
 &,ZGT3(1,ISPD3M),ZGT3(1,ISPT3L),ZGT3(1,ISPT3M)&
 &,PUT1,PVT1,PTT1,PQT1,PO3T1,PLT1,PIT1,PSPD1,PSVD1,PSVT1,PSPT1)


!---------------------------------------------------------------

RETURN
END SUBROUTINE ELSCOT1
