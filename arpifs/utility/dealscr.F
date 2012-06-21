      SUBROUTINE DEALSCR

!**** *DEALSCR* - Deallocate arrays used in screening of observations

!     Purpose.
!     -------
!           Deallocate arrays used in screening of observations

!**   Interface.
!**   ---------
!**         DEALSCR is called from routine SCREEN

!     Author.
!     -------
!        H. JARVINEN *ECMWF*

!     Modifications.
!     --------------
!        Original : 96-05-15
!        Modified JUN 1997 by K. YESSAD: add missing deallocations.

!------------------------------------------------------


      USE YOMLEVSE , ONLY : NVCOUN   ,NVPOIN   ,RSTDPL   ,GVDIST
      USE YOMSCREE , ONLY : MIDAIR   ,MIDNAI   ,MIDPAI   ,NRDBRR   ,
     &            NRDBRD   ,NREVTOT  ,NDEVTOT  ,NDOBVA   ,NDEPEX   ,
     &            NDEPNE   ,RGLSHI   ,RGLAIR   ,RGLDRI   ,
     &            RGLTOV   ,CIDAIR   ,CAMBPL


!------------------------------------------------------

!*        1.    DEALLOCATE
!               ----------

!*           1.1    DECLARED IN YOMLEVSE

      IF(ALLOCATED (NVCOUN) )  DEALLOCATE (NVCOUN)
      IF(ALLOCATED (NVPOIN) )  DEALLOCATE (NVPOIN)
      IF(ALLOCATED (RSTDPL) )  DEALLOCATE (RSTDPL)
      IF(ALLOCATED (GVDIST) )  DEALLOCATE (GVDIST)

!*           1.2    DECLARED IN YOMSCREE

      IF(ALLOCATED (MIDAIR) )  DEALLOCATE (MIDAIR)
      IF(ALLOCATED (MIDNAI) )  DEALLOCATE (MIDNAI)
      IF(ALLOCATED (MIDPAI) )  DEALLOCATE (MIDPAI)
      IF(ALLOCATED (NRDBRR) )  DEALLOCATE (NRDBRR)
      IF(ALLOCATED (NRDBRD) )  DEALLOCATE (NRDBRD)
      IF(ALLOCATED (NREVTOT) ) DEALLOCATE (NREVTOT)
      IF(ALLOCATED (NDEVTOT) ) DEALLOCATE (NDEVTOT)
      IF(ALLOCATED (NDOBVA) )  DEALLOCATE (NDOBVA)
      IF(ALLOCATED (NDEPEX) )  DEALLOCATE (NDEPEX)
      IF(ALLOCATED (NDEPNE) )  DEALLOCATE (NDEPNE)
      IF(ALLOCATED (RGLSHI) )  DEALLOCATE (RGLSHI)
      IF(ALLOCATED (RGLAIR) )  DEALLOCATE (RGLAIR)
      IF(ALLOCATED (RGLDRI) )  DEALLOCATE (RGLDRI)
      IF(ALLOCATED (RGLTOV) )  DEALLOCATE (RGLTOV)
      IF(ALLOCATED (CIDAIR) )  DEALLOCATE (CIDAIR)
      IF(ALLOCATED (CAMBPL) )  DEALLOCATE (CAMBPL)


!------------------------------------------------------

!*        2.    RETURN
!               ------

      RETURN
      END SUBROUTINE DEALSCR
