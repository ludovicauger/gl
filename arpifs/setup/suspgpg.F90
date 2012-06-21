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

USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,&
            &NFLEVG   ,NPROMA   ,NFGPUA   ,NSPEC    ,LGPUA    ,&
            &LGPQ     ,LGPO3
USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NGPTOT   ,NBDYSZ
USE YOMCT0   , ONLY : LIOGPUA  ,LMESSP
USE YOMCT3   , ONLY : LGPQINSP
USE YOMIOS   , ONLY : NIOGPUA  ,NPCKFGU  ,NEXPBGU
USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,NSLBR
USE YOMGRB   , ONLY : NGRBQ    ,NGRBO3
USE YOMGPUAB , ONLY : NLENGUB  ,GPUABUF  ,NSTAGUB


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

IF( .NOT.LMESSP )THEN

  DO JGL=1,NDGL
    ZREEL(0+NSTAGP(JGL)) = ZREEL(NLOEN(JGL)+NSTAGP(JGL))
    ZREEL(NLOEN(JGL)+1+NSTAGP(JGL)) = ZREEL(1+NSTAGP(JGL))
    ZREEL(NLOEN(JGL)+2+NSTAGP(JGL)) = ZREEL(2+NSTAGP(JGL))
  ENDDO

!     ------------------------------------------------------------------

!*       2.  ADD TO UPPER AIR GRIDPOINT WORKFILE.
!            ------------------------------------


!*       2.1  OPEN WORK FILE

  IF(LIOGPUA.AND.LGPUA) THEN
    IMAXRECS=NDGEN-NDGSA+1
    IREADS=0
    IDUM=1
    CALL MIOBUFR(NIOGPUA,IDUM,ZDUM,ZDUM,IDUM)
    CALL MIOSREC(NIOGPUA,IREADS,0,IMAXRECS,0,0)
  ENDIF

!*       2.2  READ WORK FILE

  DO JJPCT=NDGSA,NSLBR
    IF (NSLBCT(3,JJPCT)  ==  1.AND. LGPUA) THEN
      ISTROW  = MAX(1,NSLBCT(1,JJPCT))
      IENDROW = MIN(NDGL,NSLBCT(2,JJPCT))
      IST    = NCIST(ISTROW)
      IEND   = NCIEND(IENDROW)
      IPCT   = JJPCT
      LLREAD = .NOT.LDFCALL
      LLWRITE=.FALSE.
      IF(LLREAD) THEN
        CALL SC2RDG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,&
         &GPUABUF,NLENGUB,NSTAGUB(IPCT),1,LIOGPUA,&
         &IST,IEND,NPCKFGU,NEXPBGU,ZGPUA)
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
        IROF = NSTABUF(ISTROW)-1
        DO JGL =ISTROW,IENDROW
          DO JLON=0,NLOEN(JGL)+2
            IROF = IROF+1
            ZQT0(IROF,KLEVEL) = ZREEL(JLON+NSTAGP(JGL))
          ENDDO
        ENDDO
        LLWRITE=.TRUE.
      ELSEIF(KPARAM == NGRBO3) THEN
        IROF = NSTABUF(ISTROW)-1
        DO JGL =ISTROW,IENDROW
          DO JLON=0,NLOEN(JGL)+2
            IROF = IROF+1
            ZO3T0(IROF,KLEVEL) = ZREEL(JLON+NSTAGP(JGL))
          ENDDO
        ENDDO
        LLWRITE=.TRUE.
      ENDIF

!*       2.4  WRITE WORK FILE

      IF( LLWRITE )THEN
        CALL SC2WRG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,&
         &GPUABUF,NLENGUB,NSTAGUB(IPCT),1,LIOGPUA,&
         &IST,IEND,NPCKFGU,NEXPBGU,ZGPUA)
      ENDIF

    ENDIF


!*       2.5  END OF LOOP OVER PACKETS
  ENDDO

ELSE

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
      CALL SC2RDG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA &
       &,GPUABUF,NLENGUB,NSTAGUB(IPCT),JKGLO,LIOGPUA &
       &,IST,IEND,NPCKFGU,NEXPBGU,ZGPUA)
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
      CALL SC2WRG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,&
       &GPUABUF,NLENGUB,NSTAGUB(IPCT),JKGLO,LIOGPUA,&
       &IST,IEND,NPCKFGU,NEXPBGU,ZGPUA)
    ENDIF

  ENDDO
!$OMP END PARALLEL DO

ENDIF

IF(KPARAM == NGRBQ) THEN
  LGPQINSP = .TRUE.
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUSPGPG


