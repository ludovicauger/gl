      SUBROUTINE EUVGEOVD(KFLSUR,KLEV,PVOR,PDIV,PMEANU,PMEANV,PU,PV)


      USE YOMLAP   , ONLY : MYMS
      USE YOMDIM   , ONLY : NSPEC2   ,NDGLG    ,NUMP
      USE YOMGEM   , ONLY : NGPTOT   ,NBDYSZ   ,NSTAGP   ,NLOENG
      USE YOMGC    , ONLY : GM
      USE YEMDIM   , ONLY : NDGLSUR
      USE YOMCT0   , ONLY : LMESSP

#ifdef DOC

!**** *EUVGEOVD*  - Compute spectral Vor, Div & real mean wind 
!                   from spectral Vor, Div & real mean wind.
!                   WARNING : in output, PU,PV are changed into reduced wind !
!     Purpose.
!     --------
!
!**   Interface.
!     ----------
!        *CALL* *EUVGEOVD(KFLSUR,KLEV,PVOR,PDIV,PMEANU,PMEANV,PU,PV)

!        Explicit arguments :
!        --------------------
!           KFLSUR : overdimension for levels
!           KLEV   : actual number of levels
!           PVOR   : Vorticity
!           PDIV   : Divergence
!           PMEANU : Mean U
!           PMEANV : Mean V
!           PU     : Geographical wind along X axis
!           PV     : Geographical wind along Y axis


!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.    
!     ----------    

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        R. El Khatib  *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 98-03-30 from espuvvd etc.
!     ------------------------------------------------------------------
#endif

      INTEGER, INTENT(IN)    :: KFLSUR, KLEV
      REAL, INTENT(INOUT) :: PU(KFLSUR,NSPEC2), PV(KFLSUR,NSPEC2)
      REAL, INTENT(OUT)   :: PVOR(KFLSUR,NSPEC2), PDIV(KFLSUR,NSPEC2)
      REAL, INTENT(OUT)   :: PMEANU(KFLSUR), PMEANV(KFLSUR)

      REAL :: ZUB(KFLSUR), ZVB(KFLSUR)
      REAL, ALLOCATABLE :: ZUVR(:,:), ZSPEC(:,:)
      REAL, ALLOCATABLE :: ZFFTUV(:,:), ZFFTVD(:,:)

      INTERFACE
#include "eprfi1b.h"
#include "eupdspb.h"
      END INTERFACE
!      -----------------------------------------------------------

!*       1.    DIVIDE WIND BY MAP FACTOR
!              -------------------------

      ALLOCATE(ZSPEC(KFLSUR,NSPEC2))

      IF (LMESSP) THEN 

        ALLOCATE(ZUVR(NGPTOT,KLEV))

        ZSPEC(:,:)=PU(:,:) ! copy to avoid an explicit interface
        CALL ESPEREEDM(KFLSUR,KLEV,ZSPEC,ZUVR)
        DO JLEV = 1,KLEV
          ZUVR(1:NGPTOT,JLEV) = ZUVR(1:NGPTOT,JLEV)/GM(1:NGPTOT)
        ENDDO
        CALL EREESPEDM(KFLSUR,KLEV,ZSPEC,ZUVR)
        PU(:,:)=ZSPEC(:,:) ! copy to avoid an explicit interface

        ZSPEC(:,:)=PV(:,:) ! copy to avoid an explicit interface
        CALL ESPEREEDM(KFLSUR,KLEV,ZSPEC,ZUVR)
        DO JLEV = 1,KLEV
          ZUVR(1:NGPTOT,JLEV) = ZUVR(1:NGPTOT,JLEV)/GM(1:NGPTOT)
        ENDDO
        CALL EREESPEDM(KFLSUR,KLEV,ZSPEC,ZUVR)
        PV(:,:)=ZSPEC(:,:) ! copy to avoid an explicit interface

      ELSE

        ALLOCATE(ZUVR(NBDYSZ,KLEV))

        ZSPEC(:,:)=PU(:,:) ! copy to avoid an explicit interface
        CALL ESPEREESM(KFLSUR,KLEV,ZSPEC,ZUVR)
        DO JGL = 1, NDGLG
          DO JLEV = 1, KLEV
            DO JLON = 1, NLOENG(JGL)
              ZUVR(JLON+NSTAGP(JGL),JLEV) = ZUVR(JLON+NSTAGP(JGL),JLEV)
     &         /GM(JLON+NSTAGP(JGL))
            ENDDO
          ENDDO
        ENDDO
        CALL EREESPESM(KFLSUR,KLEV,ZSPEC,ZUVR)
        PU(:,:)=ZSPEC(:,:) ! copy to avoid an explicit interface

        ZSPEC(:,:)=PV(:,:) ! copy to avoid an explicit interface
        CALL ESPEREESM(KFLSUR,KLEV,ZSPEC,ZUVR)
        DO JGL = 1, NDGLG
          DO JLEV = 1, KLEV
            DO JLON = 1, NLOENG(JGL)
              ZUVR(JLON+NSTAGP(JGL),JLEV) = ZUVR(JLON+NSTAGP(JGL),JLEV)
     &         /GM(JLON+NSTAGP(JGL))
            ENDDO
          ENDDO
        ENDDO
        CALL EREESPESM(KFLSUR,KLEV,ZSPEC,ZUVR)
        PV(:,:)=ZSPEC(:,:) ! copy to avoid an explicit interface

      ENDIF

      DEALLOCATE(ZUVR)
      DEALLOCATE(ZSPEC)


!*       2.    TRANSFORM VOR, DIV & MEAN WIND INTO REDUCED WIND
!              ------------------------------------------------

      IVOR=1
      IDIV=2*KLEV+1
      IU  =1
      IV  =2*KLEV+1

      ILED=4*KLEV 
      ALLOCATE(ZFFTUV(NDGLSUR,ILED))
      ALLOCATE(ZFFTVD(NDGLSUR,ILED))

      DO JMLOC=1,NUMP

        IM=MYMS(JMLOC)
        ZFFTUV(:,:)=0.0
        ZFFTVD(:,:)=0.0

        CALL EPRFI1B(IM,ZFFTUV(1,IU),PU,1,KLEV)
        CALL EPRFI1B(IM,ZFFTUV(1,IV),PV,1,KLEV)

        CALL EUVVD(KLEV,IM,JMLOC,KLEV,ZFFTUV(1,IU),ZFFTUV(1,IV),
     &   ZFFTVD(1,IVOR),ZFFTVD(1,IDIV),ZUB,ZVB,.TRUE.)
        IF (JMLOC.EQ.1) THEN
          PMEANU(1:KLEV)=ZUB(1:KLEV) ! copy to avoid an explicit interface
          PMEANV(1:KLEV)=ZVB(1:KLEV) ! copy to avoid an explicit interface
        ENDIF

        CALL EUPDSPB(IM,1,KLEV,ZFFTVD(1,IVOR),PVOR)
        CALL EUPDSPB(IM,1,KLEV,ZFFTVD(1,IDIV),PDIV)

      ENDDO

      DEALLOCATE(ZFFTUV)
      DEALLOCATE(ZFFTVD)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EUVGEOVD
