SUBROUTINE ECOUPL1(PGTF,KENDROWL,KFIELDS,KFFIELDS,KLEN,KSTA,KPTRGP)
!**** *ECOUPL1* - Control routine for t1 coupling (caller of elscot1)
!               "A temporary bridge between transpack/ftdir_ctl_mod and elscot1"
!     Purpose.   Calls t1 coupling initiated from transpack/ftdir_ctl_mod
!     --------
!**   Interface.
!     ----------
!        *CALL* *ECOUPL1 ()
!     Author.
!     -------
!       G. Radnoti
!     Modifications.
!      G. Radnoti 19-11-01: bug correction: mandatory argument kptrgp
!      P.Smolikova 02-09-30 : interface to SC2CGAP for d4 in NH
!     --------------
!        Original : 01-03-12

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDLON, NFLEVG, NDLUXL
USE YOMMP    , ONLY : NPSP,  MYSETB, NONL, NPTRFLOFF
USE YOMGC    , ONLY : GM       ,OROG
USE YEMDIM   , ONLY : NGALEF
USE YEMBICU  , ONLY : EALFA
USE YOMGEM   , ONLY : NLOEN
!
IMPLICIT NONE
! Dummy integer arguments:
INTEGER_M :: KENDROWL
INTEGER_M :: KFIELDS
INTEGER_M :: KFFIELDS 
INTEGER_M :: KLEN
INTEGER_M :: KSTA(KENDROWL)
INTEGER_M :: KPTRGP(KFIELDS)
! Dummy array argument:
REAL_B    :: PGTF(KFIELDS,KLEN)
! Local variables
REAL_B    :: ZGT1(NDLON,KFFIELDS) 
REAL_B    :: ZGM(NDLON)
REAL_B    :: ZOROG(NDLON)
REAL_B, ALLOCATABLE ::ZALFA(:,:)
INTEGER_M :: IAT1,IDIVT1,&
             &IEND, IEND1, IENDV, IFLDSFLT, IFLDSGT1,&
             &IHVT1, IHVT1L, IHVT1M, IIT1, &
             &IIT1L, IIT1M,ILT1, &
             &ILT1L, ILT1M, INUL, IO3T1, IO3T1L, IO3T1M, &
             &IQT1, IQT1L, IQT1M, ISPD1, ISPD1L, &
             &ISPD1M, ISPT1, ISPT1L, ISPT1M, IST, &
             &ISTV, ISVD1, ISVD1L, ISVD1M, ISVT1, ISVT1L, &
             &ISVT1M, ITT1, ITT1L, ITT1M, IUT1, IUT1L, &
             &IVORT1, IVT1, IVT1L,  JGL, JJ, JI



CALL SC2CGAP(IVORT1,IDIVT1,IUT1,IVT1,IUT1L,IVT1L &
           &,IHVT1,ITT1,IQT1,IO3T1,ILT1,IIT1,ISPD1,ISVD1 &
           &,IHVT1L,ITT1L,IQT1L,IO3T1L,ILT1L,IIT1L,ISPD1L,ISVD1L &
           &,IHVT1M,ITT1M,IQT1M,IO3T1M,ILT1M,IIT1M,ISPD1M,ISVD1M &
           &,ISVT1,ISVT1L,ISVT1M,ISPT1,ISPT1L,ISPT1M,INUL,IAT1,INUL &
           &,INUL,INUL,IFLDSGT1,IFLDSFLT,.FALSE.,.FALSE.,.FALSE.&
           &,NPSP,NFLEVG,INUL,INUL,INUL,INUL)

ALLOCATE(ZALFA(NDLON,NGALEF))

DO JGL=1,KENDROWL
      ISTV=(JGL-1)*NONL(NPTRFLOFF+JGL,MYSETB)+1
      IENDV=ISTV+NONL(NPTRFLOFF+JGL,MYSETB)-1
      IST =KSTA(JGL)+1
      IEND1=IST+NDLUXL(NPTRFLOFF+JGL,MYSETB)-1
      IEND=KSTA(JGL)+NLOEN(JGL)
      ZGT1=_ZERO_
      ZALFA(1:IENDV-ISTV+1,:)=EALFA(ISTV:IENDV,:)
      ZGM(1:IENDV-ISTV+1)=GM(ISTV:IENDV)
      ZOROG(1:IENDV-ISTV+1)=OROG(ISTV:IENDV)
       DO JJ=1,KFIELDS
       DO JI=IST,IEND1
         ZGT1(JI-IST+1,KPTRGP(JJ))=PGTF(JJ,JI)
       ENDDO
       ENDDO
      CALL ELSCOT1(JGL,ZGM,ZOROG,ZALFA &
             &,ZGT1(1,IUT1),ZGT1(1,IVT1),ZGT1(1,ITT1)&
             &,ZGT1(1,IQT1),ZGT1(1,IO3T1),ZGT1(1,ILT1),ZGT1(1,IIT1)&
             &,ZGT1(1,ISPD1),ZGT1(1,ISVD1),ZGT1(1,ISVT1)&
             &,ZGT1(1,ISPT1))
       DO JJ=1,KFIELDS
       DO JI=IST,IEND
         PGTF(JJ,JI)=ZGT1(JI-IST+1,KPTRGP(JJ))
       ENDDO
       ENDDO
ENDDO
DEALLOCATE(ZALFA)
RETURN
END SUBROUTINE ECOUPL1
