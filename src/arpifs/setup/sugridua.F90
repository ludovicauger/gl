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
!      P. Marguinaud 11-Sep-2012 Refactor using IOGRIDUA_MOD, IOFLDDESC_MOD and RDFA2GP
! End Modifications
!------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : NPROMA
USE YOMDIMV  , ONLY : NFLEVG
USE YOMGEM, ONLY : NGPTOT
USE YOM_YGFL, ONLY : YGFL, YGFLC
USE YOMGFL, ONLY : GFL 
USE IOGRIDUA_MOD, ONLY : IOGRIDUA_COUNT,    &
                       & IOGRIDUA_SELECTFD, &
                       & IOGRIDUA_SELECTF,  &
                       & NIOGRIDUACT_READ
USE IOFLDDESC_MOD, ONLY : IOFLDDESC

!------------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KFILE 

!------------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JGFL, JLEV, JKGLO, IBL, IST, IEND, JROF

TYPE (IOFLDDESC), ALLOCATABLE :: YLFLDSC (:) 
REAL (KIND=JPRB), ALLOCATABLE :: ZGPBUFL (:,:) ! data fields to be read from file

INTEGER (KIND=JPIM) :: IFNUM
LOGICAL             :: LLREAD

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------------------

#include "rdfa2gp.intfb.h"

!------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUGRIDUA',0,ZHOOK_HANDLE)
!------------------------------------------------------------------------------

! setup descriptors arrays

IFNUM = 0
CALL IOGRIDUA_COUNT (NIOGRIDUACT_READ, IFNUM, KFILE=KFILE)

IF (IFNUM > 0) THEN

  ALLOCATE (YLFLDSC (IFNUM), ZGPBUFL (NGPTOT, IFNUM))

  CALL IOGRIDUA_SELECTFD (NIOGRIDUACT_READ, YLFLDSC, KFILE=KFILE)
  
  CALL RDFA2GP (IFNUM, ZGPBUFL, YLFLDSC, KFILE=KFILE)

  CALL IOGRIDUA_SELECTF (NIOGRIDUACT_READ, ZGPBUFL, YLFLDSC, KFILE=KFILE)

  DEALLOCATE (ZGPBUFL, YLFLDSC)

ENDIF

! Setup of missing fields

DO JKGLO = 1, NGPTOT, NPROMA

  IBL=(JKGLO-1)/NPROMA+1
  IST=1
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)

  DO JGFL=1,YGFL%NUMFLDS

    LLREAD = (YGFLC(JGFL)%NREQIN==1).AND.((YGFLC(JGFL)%NCOUPLING==1).OR.(KFILE/=9))

    IF (YGFLC(JGFL)%LGP) THEN

      SELECT CASE (YGFLC(JGFL)%NREQIN)

        CASE (1)

          IF (.NOT. LLREAD) THEN
            DO JLEV = 1, NFLEVG
              DO JROF = IST, IEND
                GFL(JROF,JLEV,YGFLC(JGFL)%MP,IBL)=0.0_JPRB
              ENDDO
            ENDDO
          ENDIF

        CASE (-1)

          DO JLEV = 1, NFLEVG
            DO JROF = IST, IEND
              GFL(JROF,JLEV,YGFLC(JGFL)%MP,IBL) = YGFLC(JGFL)%REFVALI
            ENDDO
          ENDDO

        CASE DEFAULT

          DO JLEV = 1, NFLEVG
            DO JROF = IST, IEND
              GFL(JROF,JLEV,YGFLC(JGFL)%MP,IBL) = 0.0_JPRB
            ENDDO
          ENDDO

      END SELECT

    ENDIF

  ENDDO

ENDDO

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
