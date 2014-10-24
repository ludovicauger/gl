SUBROUTINE SUGRIDUA(KFILE)

!**** *SUGRIDUA*  - Initialize grid-point fields (GFL) from FA file

!     Purpose.
!     --------
!          To initialize grid-point fields (GFL) from FA file ; if not required in input
!          the fields are set to zero.

!     Interface.
!     ----------
!        *CALL* *SUGRIDUA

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
!        ABOR1
!        RDPXFA 

!     Reference.
!     ----------
!        Revised data flow in IFS/Arpege (By Mats Hamrud)
!        Arpege/Aladin files package (J. Clochard, R. El Khatib, D. Paradis)

!     Author.
!     -------
!      Eric Bazile *Meteo-France*
!      Original : 95-01-12

!     Modifications.
!     --------------
!      P.Smolikova 02-09-30 : Interface to INI2SCAN2M for d4 in NH
!      R. El Khatib 03-08-06 gfl.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Y. Seity 04-11-16 Initialisation of TKE for AROME
!      Y. Bouteloup 06-April-2006 : No read of GFL in coupling file when NCOUPLING/=1
!      U. Andrae 2011-07-13: Force selected fields > 0.0_JPRB
!      R. El Khatib 10-Aug-2011 NIOLEVG management
! End Modifications
!------------------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NIOLEVG   ,NPROMA
USE YOMGEM   , ONLY : NGPTOT
USE YOM_YGFL , ONLY : YGFL     ,YGFLC &
                    & ,YA ,YG ,YI ,YL &
                    & ,YR ,YS ,YQ ,YTKE
USE YOMCT0   , ONLY : LMSGINIT
USE YOMGFL   , ONLY : GFL, GFL_MSG

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFILE 

!------------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JGFL, IGFL, JLEV, IOFF, JKGLO, IBL, IST, IEND, IGGP, JROF

INTEGER(KIND=JPIM) :: IGPFIELDS  ! max number of fields*levels to read from file

INTEGER(KIND=JPIM), ALLOCATABLE :: ILEV(:)           ! fields levels

! EXTRA VARIABLES FOR CLOUD INITIALISATION (Sibbo van der Veen, 2012)
INTEGER(KIND=JPIM) :: IBLMAX, KKFILE

CHARACTER(LEN=4),  ALLOCATABLE :: CLPREF(:) ! fields name prefix
CHARACTER(LEN=12), ALLOCATABLE :: CLSUFF(:) ! fields name suffix

REAL(KIND=JPRB), ALLOCATABLE :: ZGPFIELDS(:,:)       ! data fields to be read from file
LOGICAL         :: LLREAD, LLNONEG
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------------------

#include "abor1.intfb.h"
#include "rdpxfa.intfb.h"

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUGRIDUA',0,ZHOOK_HANDLE)

!------------------------------------------------------------------------------

!        1.    SETUP DESCRIPTORS ARRAYS
!              ------------------------

IGPFIELDS=YGFL%NUMGPFLDS*NFLEVG
ALLOCATE(CLPREF(IGPFIELDS),ILEV(IGPFIELDS),CLSUFF(IGPFIELDS))

IGFL=0
IGGP=0
DO JGFL=1,YGFL%NUMFLDS
  LLREAD = (YGFLC(JGFL)%NREQIN==1).AND.((YGFLC(JGFL)%NCOUPLING==1).OR.(KFILE/=9))
  SELECT CASE (YGFLC(JGFL)%LGP)
  CASE(.TRUE.)
    IGGP=IGGP+1
    SELECT CASE (LLREAD)
    CASE(.TRUE.)
      IGFL=IGFL+1
      IF (IGFL > YGFL%NUMGPFLDS) CALL ABOR1('SUGRIDUA : ERROR IGFL')
      IOFF=(IGFL-1)*NFLEVG 
      DO JLEV=1,NFLEVG
        CLPREF(IOFF+JLEV)='S   '
        ILEV(IOFF+JLEV)=JLEV+NIOLEVG-NFLEVG
        CLSUFF(IOFF+JLEV)=YGFLC(JGFL)%CNAME(1:12)
      ENDDO
    END SELECT
  END SELECT
ENDDO
IF (IGGP /= YGFL%NUMGPFLDS) CALL ABOR1('SUGRIDUA : ERROR IGGP')

!        2.    READ AND DISTRIBUTE GRID-POINT FIELDS
!              -------------------------------------

IGGP=IGFL*NFLEVG
ALLOCATE(ZGPFIELDS(NGPTOT,IGGP))
CALL RDPXFA(ZGPFIELDS,CLPREF,ILEV,CLSUFF,IGGP,KFILE)
DEALLOCATE(CLPREF,ILEV,CLSUFF)

!        3.    COPY GRIDPOINT FIELDS TO BUFFER
!              -------------------------------

DO JKGLO=1,NGPTOT,NPROMA
  IBL=(JKGLO-1)/NPROMA+1
  IST=1
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IGFL=0
  DO JGFL=1,YGFL%NUMFLDS
    LLREAD = (YGFLC(JGFL)%NREQIN==1).AND.((YGFLC(JGFL)%NCOUPLING==1).OR.(KFILE/=9))
    SELECT CASE (YGFLC(JGFL)%LGP)
    CASE(.TRUE.)
      SELECT CASE (YGFLC(JGFL)%NREQIN)
      CASE(1)
        SELECT CASE (LLREAD)
        CASE(.TRUE.)
          LLNONEG = (YGFLC(JGFL)%CNAME == YA%CNAME .OR. &
                   & YGFLC(JGFL)%CNAME == YG%CNAME .OR. &
                   & YGFLC(JGFL)%CNAME == YI%CNAME .OR. &
                   & YGFLC(JGFL)%CNAME == YL%CNAME .OR. &
                   & YGFLC(JGFL)%CNAME == YR%CNAME .OR. &
                   & YGFLC(JGFL)%CNAME == YS%CNAME .OR. &
                   & YGFLC(JGFL)%CNAME == YQ%CNAME .OR. &
                   & YGFLC(JGFL)%CNAME == YTKE%CNAME )
          IGFL=IGFL+1
          IOFF=(IGFL-1)*NFLEVG 
          DO JLEV=1,NFLEVG
            DO JROF=IST,IEND
              GFL(JROF,JLEV,YGFLC(JGFL)%MP,IBL)=ZGPFIELDS(JROF+JKGLO-1,IOFF+JLEV)
              IF (GFL(JROF,JLEV,YGFLC(JGFL)%MP,IBL)<0.0_JPRB .AND. LLNONEG) THEN
                  GFL(JROF,JLEV,YGFLC(JGFL)%MP,IBL)=0.0_JPRB
              ENDIF
            ENDDO
          ENDDO
        CASE DEFAULT
          DO JLEV=1,NFLEVG
            DO JROF=IST,IEND
              GFL(JROF,JLEV,YGFLC(JGFL)%MP,IBL)=0.0_JPRB
            ENDDO
          ENDDO
        END SELECT
      CASE(-1)
        DO JLEV=1,NFLEVG
          DO JROF=IST,IEND
            GFL(JROF,JLEV,YGFLC(JGFL)%MP,IBL)=YGFLC(JGFL)%REFVALI
          ENDDO
        ENDDO
      CASE DEFAULT
        DO JLEV=1,NFLEVG
          DO JROF=IST,IEND
            GFL(JROF,JLEV,YGFLC(JGFL)%MP,IBL)=0.0_JPRB
          ENDDO
        ENDDO
      END SELECT
    END SELECT
  ENDDO
ENDDO

DEALLOCATE(ZGPFIELDS)

!
! READ CLOUD MASK (NWC SAF) AND CLOUD TOP TEMPERATURE (MSG) 
! AND CLOUD BASE HEIGHT (SYNOP)
!

IF (LMSGINIT) THEN

  IGGP=3
  IBLMAX = (NGPTOT-1)/NPROMA + 1
  ALLOCATE(ZGPFIELDS(NGPTOT,IGGP))
  ALLOCATE(CLPREF(IGGP),ILEV(IGGP),CLSUFF(IGGP))
  IF(.NOT. ALLOCATED(GFL_MSG))  ALLOCATE(GFL_MSG(NPROMA,IGGP,IBLMAX))

  ILEV(1)=1
  ILEV(2)=1
  ILEV(3)=1
  CLPREF(1)='S   '
  CLPREF(2)='S   '
  CLPREF(3)='S   '
  CLSUFF(1)='CLOUD_WATER ' ! cloud amount
  CLSUFF(2)='CLOUD_FRACTI' ! cloud top temperature
  CLSUFF(3)='HUMI.SPECIFI'  ! cloud base height

  KKFILE=7
  CALL RDPXFA(ZGPFIELDS,CLPREF,ILEV,CLSUFF,IGGP,KKFILE)
!**********
  DO JKGLO=1,NGPTOT,NPROMA
    IBL=(JKGLO-1)/NPROMA+1
    IST=1
    IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IGFL=0
    DO JGFL=1,3 ! YGFL%NUMFLDS
      IGFL=IGFL+1
      IOFF=IGFL-1
      JLEV=1
       DO JROF=IST,IEND
         GFL_MSG(JROF,JGFL,IBL)=ZGPFIELDS(JROF+JKGLO-1,IOFF+JLEV)
       ENDDO
    ENDDO
  ENDDO

!**********
  DEALLOCATE(ZGPFIELDS,CLPREF,ILEV,CLSUFF)
ENDIF  !  END READING CLOUD MASK AND SYNOP

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUGRIDUA',1,ZHOOK_HANDLE)
END SUBROUTINE SUGRIDUA
