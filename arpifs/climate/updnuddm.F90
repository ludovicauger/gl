SUBROUTINE UPDNUDDM(KGP)

!**** *UPDNUDDM*

!     PURPOSE.
!     --------

!     Updates the reference fields for nudging - distributed version

!**   INTERFACE.
!     ----------

!     CALL UPDNUDDM(KGP)
!              KGP = number of grid-point fields for nudging 


!     METHOD.
!     -------

!     Reads the analyses for 7 6h-ranges and fills the spectral and gridpoint
!      arrays

!     EXTERNALS.
!     ----------

!     UPDCAL
!     CHIEN
!     FAITOU
!     FADIES
!     FACILE
!     FAIRME
!     SC2RDG
!     SC2WRG
!     SPREORD

!     AUTHORS.
!     --------

!         M. DEQUE  JUL 96 .

!     MODIFICATIONS.
!     --------------
!     L.Isaksen  96-12-12 : Distributed memory version of spectral fields
!     M.Deque    98-03-04 : No more test on the hour of the ARPEGE files 
!     M.Hamrud   00-08-03 : Remove most of code as it does not work 
!                           with message passing 


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGSUR   ,NDGSA    ,NDGSAG   ,&
            &NDGEN    ,NDLON    ,NDLSM    ,NFLEV    ,NFLEVL   ,&
            &NFPASS   ,NPROMA   ,NSMAX    ,NSEFRE   ,NSPEC2G  ,&
            &NSPEC2
USE YOMLUN   , ONLY : NULOUT   ,NULCL1
USE YOMCST   , ONLY : RDAY
USE YOMGEM   , ONLY : VALH     ,VBH      ,&
            &NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,RSTRET   ,VP00
USE YOMLEG   , ONLY : RMU
USE YOMLAP   , ONLY : NVALUE   ,NVAINDX  ,RLAPDI
USE YOMDPHY  , ONLY : NGP
USE YOMCT0   , ONLY : NQUAD
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS   ,NSTADD
USE YOMGPPB  , ONLY : GPPBUF
USE YOMNUD   , ONLY : NFNUDG   ,LNUDDI   ,LNUDLP   ,LNUDRM   ,&
            &LNUDSD   ,LNUDSH   ,LNUDSM   ,LNUDST   ,LNUDSV   ,&
            &LNUDTE   ,LNUDVO
USE YOMSNU   , ONLY : TNUDTE   ,TNUDSH   ,TNUDDI   ,TNUDVO   ,&
            &TNUDSV   ,TNUDLP
USE YOMMP    , ONLY : MYLEVS
USE PTRGPD   , ONLY : MVUST    ,MVUSM    ,MVURM    ,MVUSD


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KGP



REAL_B :: ZREAL(NDLON*(NDGL+2))
REAL_B :: ZFIELD(0:NDLSM,KGP,NDGSA:NDGEN)
REAL_B :: ZSP1(NSEFRE),ZSP2(NSPEC2G)
REAL_B :: ZSPECG(NSPEC2G)
REAL_B :: ZGP (NPROMA,NGP)
INTEGER_M :: ILMOIS(12),IDATEF(11)
CHARACTER CLNOMC*16, CLNOMF*14, CLSTTO*7, CLSTTF*6
CHARACTER CLNOMS*16

!     LOCAL INTEGER SCALARS
INTEGER_M :: IA0, IAN, IDAY, IDEB2, IEND, IFIELD, IFIN,&
             &IGL1, IGL2, IGLEN, IGLST, IGPTSK, IHOUR, &
             &IINC, IINDEX, IINF, IIYEAR, IJ0, IJOUR, ILEV, &
             &IM0, IMAXRECS, IMOIS, IMONTH, INBARI, INBARP, &
             &INDEX, INIMES, INIVAU, IPCT, IREADS, IREP, &
             &IROF, IST, IYEAR, JF, JGL, JGLSUR, JJPCT, &
             &JLEV, JLON, JPASS, JSP, JSTEP

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLERFA, LLFICP, LLIMST, LLNOMM, LLPOLE

!     LOCAL REAL SCALARS
REAL_B :: ZDUM, ZEPS, ZNP, ZSP

#include "fcttim.h"

INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE

CALL ABOR1('UPDNUDDM: NOT YET DISTRIBUTED ')


RETURN
END SUBROUTINE UPDNUDDM
