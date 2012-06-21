SUBROUTINE ELSCO (KGL,PALFA &
 &,PUT0,PVT0,PTT0,PQT0,PLT0,PIT0,PSPD0,PSVD0,PSVT0,PSPT0)

!**** *ELSCO* - Coupling and Doubly-periodicisation

!     Purpose : Allocate memory to GT3,
!     -------   compute adresses of XT3 in  GT3
!               initialize GT3
!               Relaxation and  doubly-periodicisation

!** Interface :
!   ----------
!              *CALL* *ELSCO(....)
!              Explicit arguments :
!              -------------------
!              KGL1 - first y dimension in packets (input)
!              KGL2 - last y dimension in packets (input)
!              KPROC- number of packet
!              PUT0      : zonal wind time t
!              PVT0      : meridional wind time t
!              PTT0      : temperature time t
!              PQT0      : humidity time t
!              PLT0      : liquid water time t
!              PIT0      : ice          time t
!              PSPD0     : pressure deparure   (nh dyn) time t
!              PSVD0     : vertical divergence (nh dyn) time t
!              PSVT0     : passiv scalars time t
!              PSPT0     : surface pressure variable time t
!          Implicit arguments :  Plenty : dimensions, I/O control, scan
!          -------------------   control, etc
!     Method.
!     ------
!     Externals.
!     ---------
!            SC2CGAP : Compute adresses  for UT3 ... SPT3
!            ESC2R   : Put large scale fields into GT3
!            ESRLX   : Relaxation and Doubly-periodicisation
!     Reference.
!     ---------
!     Documentation of ARPEGE/ALADIN
!     Author.
!     ------
!        V. Ducrocq   *CNRM/GMAP*    METEO-FRANCE

!     Modifications.
!     -------------
!        Original : 92-04-22
!        Major rewrite for new coupling : A. Joly, 5/10/92
!        Introduce ITIMLEV to arg. list calling ESC2R: G. Radnoti 14/01/1994
!        New variables and suppressing derivatives   : R. Bubnova 07/02/1995
!        Modified : 95-06-03  F90-LD
!        Modified : 96-06-121  L.D. ->AL06
!        R. El Khatib 99-04-07 : modified ESC2R
!----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LMESSP
USE YOMDIM   , ONLY : NDLON    ,NFLEVG   ,NFPASS
USE YEMDIM   , ONLY : NG3D3    ,NG2D3    ,NGALEF
USE YOMSC2   , ONLY : NCIST    ,NCIEND
USE YOMMP    , ONLY : MYSETB   ,NONL     ,NPTRFLOFF


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KGL




REAL_B :: PUT0(NDLON,NFLEVG)
REAL_B :: PVT0(NDLON,NFLEVG)
REAL_B :: PTT0(NDLON,NFLEVG)
REAL_B :: PQT0(NDLON,NFLEVG)
REAL_B :: PLT0(NDLON,NFLEVG)
REAL_B :: PIT0(NDLON,NFLEVG)
REAL_B :: PSPD0(NDLON,NFLEVG)
REAL_B :: PSVD0(NDLON,NFLEVG)
REAL_B :: PSVT0(NDLON,NFLEVG,NFPASS)
REAL_B :: PSPT0(NDLON)

REAL_B :: PALFA (NDLON,NGALEF)
REAL_B :: ZGT3 (NDLON,NG3D3*NFLEVG+NG2D3)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAT3, IEND, IEVT3, IFIELDS, IFLDSFLT, IGPTSK,&
             &IHVT3, IHVT3L, IHVT3M, IIT3, IIT3L, IIT3M, &
             &ILT3, ILT3L, ILT3M, INUL, IO3T3, IO3T3l, &
             &IO3T3M, IQT3, IQT3L, IQT3M, ISPD3, ISPD3L, &
             &ISPD3M, ISPT3, ISPT3L, ISPT3M, IST, ISVD3, &
             &ISVD3L, ISVD3M, ISVT3, ISVT3L, ISVT3M, ITASK, &
             &ITIMLEV, ITT3, ITT3L, ITT3M, IUT3, IUT3L, &
             &IVIDT3, IVORT3, IVT3, IVT3L

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLDER, LLGP


!-----------------------------------------------------------------------

CALL TSKVAL(ITASK,IGPTSK)
IFIELDS=NG3D3*NFLEVG+NG2D3

!------------------------------------------------------------------------
!*     2. COMPUTE ADRESSES
!        ----------------
!ld
ILT3  = IFIELDS
IIT3  = IFIELDS
IIT3  = IFIELDS
ISPD3 = IFIELDS
ISVD3 = IFIELDS
ISVT3 = IFIELDS
ISPT3 = IFIELDS

LLDER = .FALSE.
CALL SC2CGAP(IVORT3,IVIDT3,IUT3,IVT3,IUT3L,IVT3L,&
 &IHVT3,ITT3,IQT3,IO3T3,ILT3,IIT3,ISPD3,ISVD3,IHVT3L,ITT3L,IQT3L,&
 &IO3T3l,ILT3L,IIT3L,ISPD3L,ISVD3L,IHVT3M,ITT3M,IQT3M,IO3T3M,ILT3M,&
 &IIT3M,ISPD3M,ISVD3M,ISVT3,ISVT3L,ISVT3M,ISPT3,ISPT3L,ISPT3M,&
 &IEVT3,&
 &IAT3,INUL,INUL,INUL,IFIELDS,IFLDSFLT,LLDER,.FALSE.,&
 &.FALSE.,1,NFLEVG)

!-----------------------------------------------------------------------
!*     3. INITIALIZE GT3
!        --------------


ITIMLEV=0
LLGP=.TRUE.
CALL ESC2R(ITIMLEV,LLGP,KGL,IFIELDS,ZGT3,NDLON)

!-----------------------------------------------------------------------
!*     4. RELAXATION AND DOUBLY PERIODICISATION
!        -------------------------------------
!          4.2  RELAXATION
!               ----------
IF (LMESSP) THEN
  IST =1
  IEND=NONL(NPTRFLOFF+KGL,MYSETB)
ELSE
  IST = 1
  IEND= NCIEND(KGL)-NCIST(KGL)+1
ENDIF

CALL ESRLX(NDLON,IST,IEND,NFLEVG,NGALEF,PALFA &
 &,ZGT3(1,IUT3),ZGT3(1,IVT3),ZGT3(1,ITT3),ZGT3(1,IQT3)&
 &,ZGT3(1,ILT3),ZGT3(1,IIT3),ZGT3(1,ISPD3),ZGT3(1,ISVD3)&
 &,ZGT3(1,ISVT3),ZGT3(1,ISPT3)&
 &,PUT0,PVT0,PTT0,PQT0,PLT0,PIT0,PSPD0,PSVD0,PSVT0,PSPT0)
!---------------------------------------------------------------

RETURN
END SUBROUTINE ELSCO
