SUBROUTINE GPNORM2(KFIELDS,KSTAF,PGPBUF)

!**** *GPNORM2*  - ROUTINE FOR CALCULATING GRID POINT NORM OF
!                  DATA STRUCTURES WRITTEN WITH SC2WRG

!     PURPOSE.
!     --------


!**   INTERFACE.
!     ----------

!        *CALL* *GPNORM2(...)*

!        INPUT:

!        KFIELDS   - number of fields to be extracted from wrk file
!        KSTAF     - first field to be extracted
!        PGPBUF    - memory buffer ( used in case of no real IO)


!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        L. Isaksen *ECMWF*

!     MODIFICATIONS.
!     --------------
!       Original : 96-07-07  Based on extgpf.F

!     -----------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NPROMA
USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,NSLBR
USE YOMCT0   , ONLY : LMESSP
USE YOMGEM   , ONLY : NLOEN    ,NGPTOT
USE GRIDPOINT_BUFFERS , ONLY : gridpoint_buffer


IMPLICIT NONE



INTEGER_M,INTENT(IN)  :: KFIELDS
INTEGER_M,INTENT(IN)  :: KSTAF
TYPE(gridpoint_buffer),INTENT(IN)  :: PGPBUF


! === END OF INTERFACE BLOCK ===
REAL_B :: ZFIELD(NGPTOT,KFIELDS)
REAL_B :: ZGPP(NPROMA,PGPBUF%IFIELDS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDUM, IEND, IENDROW, IMAXRECS, IPCT, IPTR,&
             &IREADS, IROF, IST, ISTGLO, ISTROW, ITYPE, &
             &JF, JJPCT, JK, JKGLO, JLAT, JLON

!     LOCAL REAL SCALARS
REAL_B :: ZDUM


INTERFACE
#include "sc2rdg.h"
END INTERFACE


!     -----------------------------------------------------------------

!--- LOOP OVER LATITUDES

IF (LMESSP) THEN

  IPCT=1
!$OMP PARALLEL DO PRIVATE(JKGLO,IST,IEND,ZGPP,JF,JK)
  MESSP_LOOP : DO JKGLO=1,NGPTOT,NPROMA
    IST=1
    IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    CALL SC2RDG(PGPBUF,IPCT,JKGLO,IST,IEND,ZGPP)

!---      LOOP OVER NPROMA PACKAGE (Message Passing version)

    DO JF=1,KFIELDS
      DO JK=IST,IEND
        ZFIELD(JKGLO-1+JK,JF) = ZGPP(JK,JF+KSTAF-1)
      ENDDO
    ENDDO
  ENDDO  MESSP_LOOP
!$OMP END PARALLEL DO

ELSE


  IROF=0
  SHMEM_LOOP : DO JJPCT=NDGSA,NSLBR
    IF (NSLBCT(3,JJPCT)  ==  1 ) THEN
      ISTROW  = MAX(1,NSLBCT(1,JJPCT))
      IENDROW = MIN(NDGL,NSLBCT(2,JJPCT))
      IPCT    = JJPCT
      IST     = NCIST(ISTROW)
      IEND    = NCIEND(IENDROW)
      CALL SC2RDG(PGPBUF,IPCT,1,IST,IEND,ZGPP)
      DO JLAT=ISTROW,IENDROW

!--- LOOP OVER LONGITUDES  (Shared Memory version)

        DO JLON=1,NLOEN(JLAT)
          IROF = IROF+1
          IPTR = NSTABUF(JLAT)+JLON
          DO JF=1,KFIELDS
            ZFIELD(IROF,JF) = ZGPP(IPTR,JF+KSTAF-1)
          ENDDO
        ENDDO
      ENDDO
    ENDIF
  ENDDO  SHMEM_LOOP
ENDIF

!--- Now we have all the points in an NGPTOT data structure form
!    and we can calculate grid point norms

ISTGLO=1
ITYPE=1
CALL GPNORM1(ZFIELD,NGPTOT,KFIELDS,ISTGLO,ITYPE)

!     -----------------------------------------------------------------

RETURN
END SUBROUTINE GPNORM2
