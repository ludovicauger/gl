SUBROUTINE SUSPGPG(PFPDAT,KPARAM,KLEVEL,LDFCALL)

!**** *SUSPGPG*  - Initialize some upper air gridpoint fields from
!                  spectral GRIB.

!     Purpose.
!     --------
!           Initialize the some upper air gridpoint fields of the model
!           from spectral GRIB file(s)

!**   Interface.
!     ----------
!        *CALL* *SUSPGPG(.....)*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  SPEREE - spectral to grid-point transform
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS


!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 94-06-13
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!        Modified : 95-12-22 M.Hamrud    Change of ZREEL layout
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of LLPOLE and code under LRPOLE, LLPOLE.
!          - removal of argument LLPOLE in 'CALL SPEREE'.
!        Modified : 98-11-06 E.Holm      Ozone included
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : &
            &NFLEVG   ,NPROMA   ,NFGPUA   ,NSPEC    ,LGPUA    ,&
            &LGPQ     ,LGPO3
USE YOMGEM   , ONLY : NGPTOT   ,NBDYSZ
USE YOMCT3   , ONLY : LGPQINSP
USE YOMGRB   , ONLY : NGRBQ    ,NGRBO3
USE YOMGPUAB , ONLY : GPUABUF


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEVEL
INTEGER_M :: KPARAM

!     DUMMY LOGICAL SCALARS
LOGICAL LDFCALL





REAL_B :: PFPDAT(2*NSPEC)
REAL_B :: ZREEL(NBDYSZ)
REAL_B,TARGET  :: ZGPUA(NPROMA,NFGPUA)
REAL_B,POINTER :: ZQT0 (:,:), ZO3T0 (:,:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDUM, IEND, IENDROW, IMAXRECS, IPCT, IPT,&
             &IREADS, IROF, IST, ISTROW, JGL, JJPCT, JKGLO, &
             &JL, JLON

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLREAD, LLWRITE

!     LOCAL REAL SCALARS
REAL_B :: ZDUM


INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1.  CONVERT TO GRIDPOINT SPACE.
!            ---------------------------

CALL SPEREE(1,1,PFPDAT,ZREEL)


IPCT=1
!$OMP PARALLEL DO &
!$OMP&PRIVATE(JKGLO,IST,IEND,LLREAD,LLWRITE,ZGPUA,ZQT0,ZO3T0,IPT,JL)
DO JKGLO=1,NGPTOT,NPROMA

!*       2.2  READ WORK FILE

  IST =1
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  LLREAD = .NOT.LDFCALL
  LLWRITE=.FALSE.
  IF(LLREAD) THEN
    CALL SC2RDG(GPUABUF,IPCT,JKGLO,IST,IEND,ZGPUA)
  ENDIF
  IPT = 0
  IF (LGPQ) THEN
    ZQT0  => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
    IPT  = IPT +NFLEVG
  ENDIF
  IF (LGPO3) THEN
    ZO3T0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
    IPT  = IPT +NFLEVG
  ENDIF

!*       2.3   COPY DATA INTO WORKFILE

  IF(KPARAM == NGRBQ) THEN
    DO JL=IST,IEND
      ZQT0(JL,KLEVEL) = ZREEL(JKGLO+JL-1)
    ENDDO
    LLWRITE=.TRUE.
  ELSEIF(KPARAM == NGRBO3) THEN
    DO JL=IST,IEND
      ZO3T0(JL,KLEVEL) = ZREEL(JKGLO+JL-1)
    ENDDO
    LLWRITE=.TRUE.
  ENDIF

!*       2.4  WRITE WORK FILE

  IF( LLWRITE )THEN
    CALL SC2WRG(GPUABUF,IPCT,JKGLO,IST,IEND,ZGPUA)
  ENDIF

ENDDO
!$OMP END PARALLEL DO


IF(KPARAM == NGRBQ) THEN
  LGPQINSP = .TRUE.
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUSPGPG


