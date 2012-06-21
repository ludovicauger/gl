SUBROUTINE WRGRIDUA(KFILE)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMGEM   , ONLY : NGPTOT
USE YOM_YGFL , ONLY : YGFL     ,YGFLC
USE YOMGFL   , ONLY : GFL

#ifdef DOC

!**** *WRGRIDUA*  - Write out grid-point fields (GFL) to FA file

!     Purpose.
!     --------
!        To write out grid-point fields (GFL) to FA file           

!**   Interface.
!     ----------
!        *CALL* *WRGRIDUA*

!        Explicit arguments :  
!        ------------------

!        KFILE : an indicator for which  file is to be read         

!        Implicit arguments :
!        ------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------


!     Reference.
!     ----------
!        Revised data flow in IFS/Arpege (By Mats Hamrud)
!        Arpege/Aladin files package (J. Clochard, R. El Khatib, D. Paradis)

!     Author.
!     -------
!        *Meteo-France*

!     Modifications.
!     --------------
!        Original : 01-03-21 S. Ivatek-Sahdan
!        02-09-30 P. Smolikova - interface to INI2SCAN2M for d4 in NH
!        R. El Khatib 03-08-06 gfl.
!------------------------------------------------------------------------------
#endif


IMPLICIT NONE


INTEGER_M, INTENT(IN) :: KFILE

INTEGER_M :: JGFL, IGFL, JLEV, IOFF, JKGLO, IBL, IST, IEND, IGGP, JROF

INTEGER_M :: IGPFIELDS  ! max number of fields*levels to write to file

INTEGER_M, ALLOCATABLE :: ILEV(:)           ! fields levels

CHARACTER(LEN=4),  ALLOCATABLE :: CLPREF(:) ! fields name prefix
CHARACTER(LEN=12), ALLOCATABLE :: CLSUFF(:) ! fields name suffix

REAL_B, ALLOCATABLE :: ZGPFIELDS(:,:)       ! data fields to be written to file

INTERFACE
#include "sc2rdg.h"
END INTERFACE

!------------------------------------------------------------------------------

!        1.    SETUP DESCRIPTORS ARRAYS
!              ------------------------

IGPFIELDS=YGFL%NUMGPFLDS*NFLEVG
ALLOCATE(CLPREF(IGPFIELDS),ILEV(IGPFIELDS),CLSUFF(IGPFIELDS))

IGFL=0
IGGP=0
DO JGFL=1,YGFL%NUMFLDS
  SELECT CASE (YGFLC(JGFL)%LGP)
    CASE(.TRUE.)
      IGGP=IGGP+1
      SELECT CASE (YGFLC(JGFL)%LREQIN)
        CASE(.TRUE.)
          IGFL=IGFL+1
          IF (IGFL > YGFL%NUMGPFLDS) CALL ABOR1('WRGRIDUA : ERROR IGFL')
          IOFF=(IGFL-1)*NFLEVG
          DO JLEV=1,NFLEVG
            CLPREF(IOFF+JLEV)='S   '
            ILEV(IOFF+JLEV)=JLEV
            CLSUFF(IOFF+JLEV)=YGFLC(JGFL)%CNAME(1:12)
          ENDDO
      END SELECT
  END SELECT
ENDDO
IF (IGGP /= YGFL%NUMGPFLDS) CALL ABOR1('WRGRIDUA : ERROR IGGP')


!        3.    COPY GRIDPOINT FIELDS FROM BUFFER
!              ---------------------------------

IGGP=IGFL*NFLEVG
ALLOCATE(ZGPFIELDS(NGPTOT,IGGP))
DO JKGLO=1,NGPTOT,NPROMA
  IBL=(JKGLO-1)/NPROMA+1
  IST=1
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IGFL=0
  DO JGFL=1,YGFL%NUMFLDS
    SELECT CASE (YGFLC(JGFL)%LGP)
      CASE(.TRUE.)
        SELECT CASE (YGFLC(JGFL)%LREQIN)
          CASE(.TRUE.)
            IGFL=IGFL+1
            IOFF=(IGFL-1)*NFLEVG
            DO JLEV=1,NFLEVG
              DO JROF=IST,IEND
                ZGPFIELDS(JROF+JKGLO-1,IOFF+JLEV)=GFL(JROF,JLEV,YGFLC(JGFL)%MP,IBL)
              ENDDO
            ENDDO
        END SELECT
    END SELECT
  ENDDO
ENDDO


!*       3.    RESUME AND WRITE OUT GRID-POINT FIELDS
!              --------------------------------------

CALL WRGP2FA(ZGPFIELDS,CLPREF,ILEV,CLSUFF,IGGP,KFILE)
DEALLOCATE(CLPREF,ILEV,CLSUFF)
DEALLOCATE(ZGPFIELDS)

!------------------------------------------------------------------------------

END SUBROUTINE WRGRIDUA
