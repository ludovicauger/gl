SUBROUTINE FSPGLHLAG

!**** *FSPGLHLAG*  - Fourrier space diffusion - lagged case

!     Purpose.
!     --------
!     To apply Fourrier space diffusion on the model state

!**   Interface.
!     ----------
!        *CALL* *FSPGLHLAG

!        Explicit arguments :
!        --------------------


!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!       Inverse transform, then direct transform on VOR, DIV and the thermodynamical variables

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!       R. El Khatib *METEO-FRANCE* 

!     Modifications.
!     --------------
!       Original : 02-03-18
!      02-11-27  JM Audoin modification suite appel a SC2CGAP
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NCONF    ,LRUBC    , LNHDYN
USE YOMFHD   , ONLY : LFGPHD
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NGPBLKS  ,NFPASS   ,LADER
USE YOMGEM   , ONLY : NGPTOT
USE YOMOMPDIST , ONLY : GPP

IMPLICIT NONE

CHARACTER(LEN=9) :: CLCONF

INTEGER_M :: IVORT0,IDIVT0,IUT0,IVT0,IUT0L,IVT0L,IHVT0,ITT0,IQT0,IO3T0,ILT0,&
            &IIT0,ISPD0,ISVD0,IHVT0L,ITT0L,IQT0L,IO3T0L,ILT0L,IIT0L,ISPD0L,&
            &ISVD0L,IHVT0M,ITT0M,IQT0M,IO3T0M,ILT0M,IIT0M,ISPD0M,ISVD0M,ISVT0,&
            &ISVT0L,ISVT0M,ISPT0,ISPT0L,ISPT0M,IEVT0,IAT0,INUL,IFLDSGT0,&
            &IFLDSFLT,IGT1,IUT1,IVT1,ISPT1,ITT1,IQT1,IO3T1,ILT1,IIT1,IAT1,&
            &ISPD1,ISVD1,ISVT1,IVVELPP,ITPP,IGPUA,IFLDSGT1
INTEGER_M :: JKGLO, IBL, IST, IEND, JLEV, JVAR, IOFF

LOGICAL :: LLDERR, LL2D, LLVFP, LLHFP, LLJGNR, LLOROG

REAL_B, ALLOCATABLE :: ZGT1(:,:,:)

!     ------------------------------------------------------------------

! This routine no longer works with the GFL changes, routine SC2CGAP is
! gone, the switches LSPQ etc. are gone and GPP now only has a specialized
! used with Full-Pos. To be revived if neccessary. Mats Hamrud

CALL ABOR1('FSPGLHLAG: THIS ROUTINE IS BROKEN/GFL')


!!$CLCONF='0AA000GG0'
!!$LFGPHD=.TRUE.
!!$CALL INI1SCAN2M(CLCONF,NCONF,LLDERR,LL2D,LLVFP,LLHFP,LLJGNR)
!!$LLOROG=.FALSE.
!!$IF (.NOT.LADER) THEN
!!$  CALL ABOR1('FSPGLHLAG : NEEDS LADER=.TRUE.')
!!$ENDIF
!!$
!!$CALL TRANSINVH(CLCONF)
!!$
!!$CALL SC2CGAP(IVORT0,IDIVT0,IUT0,IVT0,IUT0L,IVT0L,IHVT0,ITT0,IQT0,IO3T0,ILT0,&
!!$ &IIT0,ISPD0,ISVD0,IHVT0L,ITT0L,IQT0L,IO3T0L,ILT0L,IIT0L,ISPD0L,ISVD0L,IHVT0M,&
!!$ &ITT0M,IQT0M,IO3T0M,ILT0M,IIT0M,ISPD0M,ISVD0M,ISVT0,ISVT0L,ISVT0M,ISPT0,&
!!$ &ISPT0L,ISPT0M,IEVT0,IAT0,INUL,INUL,INUL,IFLDSGT0,IFLDSFLT,LLDERR,LLOROG,&
!!$ &LRUBC,1,NFLEVG,&
!!$ &INUL,INUL,INUL,INUL)
!!$CALL INI2SCAN2M(CLCONF(8:8),LLHFP,IGT1,IUT1,IVT1,ISPT1,ITT1,IQT1,IO3T1,ILT1,&
!!$ &IIT1,IAT1,ISPD1,ISVD1,ISVT1,IVVELPP,ITPP,IGPUA,IFLDSGT1)
!!$
!!$ALLOCATE(ZGT1(NPROMA,IFLDSGT1,NGPBLKS))
!!$
!!$DO JKGLO=1,NGPTOT,NPROMA
!!$  IBL=(JKGLO-1)/NPROMA+1
!!$  IST=1
!!$  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
!!$! Fill the copy ZGT1 with the needed variables
!!$  ZGT1(IST:IEND,ISPT1,IBL)=GPP(IST:IEND,ISPT0,IBL)
!!$  DO JLEV=0,NFLEVG-1
!!$    ZGT1(IST:IEND,IUT1+JLEV,IBL)=GPP(IST:IEND,IVORT0+JLEV,IBL)
!!$    ZGT1(IST:IEND,IVT1+JLEV,IBL)=GPP(IST:IEND,IDIVT0+JLEV,IBL)
!!$    ZGT1(IST:IEND,ITT1+JLEV,IBL)=GPP(IST:IEND,ITT0+JLEV,IBL)
!!$    IF (LSPQ) ZGT1(IST:IEND,IQT1+JLEV,IBL)=GPP(IST:IEND,IQT0+JLEV,IBL)
!!$    IF (LSPO3) ZGT1(IST:IEND,IO3T1+JLEV,IBL)=GPP(IST:IEND,IO3T0+JLEV,IBL)
!!$    IF (LSPL) ZGT1(IST:IEND,ILT1+JLEV,IBL)=GPP(IST:IEND,ILT0+JLEV,IBL)
!!$    IF (LSPI) ZGT1(IST:IEND,IIT1+JLEV,IBL)=GPP(IST:IEND,IIT0+JLEV,IBL)
!!$    IF (LSPA) ZGT1(IST:IEND,IAT1+JLEV,IBL)=GPP(IST:IEND,IAT0+JLEV,IBL)
!!$    IF (LNHDYN) ZGT1(IST:IEND,ISPD1+JLEV,IBL)=GPP(IST:IEND,ISPD0+JLEV,IBL)
!!$    IF (LNHDYN) ZGT1(IST:IEND,ISVD1+JLEV,IBL)=GPP(IST:IEND,ISVD0+JLEV,IBL)
!!$    DO JVAR=1,NFPASS
!!$      IOFF=(JVAR-1)*NFLEVG
!!$      ZGT1(IST:IEND,ISVT1+JLEV+IOFF,IBL)=GPP(IST:IEND,ISVT0+JLEV+IOFF,IBL)
!!$    ENDDO
!!$  ENDDO
!!$! Fill back GPP (input to the direct transforms)
!!$  DO JLEV=1,IFLDSGT1
!!$    GPP(IST:IEND,JLEV,IBL)=ZGT1(IST:IEND,JLEV,IBL) 
!!$  ENDDO 
!!$ENDDO
!!$
!!$DEALLOCATE(ZGT1)
!!$
!!$CALL TRANSDIRH(CLCONF)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE FSPGLHLAG
