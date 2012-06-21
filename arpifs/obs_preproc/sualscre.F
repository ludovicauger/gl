      SUBROUTINE SUALSCRE

!**** *SUALSCRE* - Allocate the OBS. RELATED arrays

!     Purpose.
!     -------
!           Allocation of the tables for observation screening

!**   Interface.
!**   ---------
!**         SUALSCRE is called from routine SCREEN

!     Author: HEIKKI JARVINEN
!     Date  : 95-10-18

!     Modifications
!     -------------

!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMSCREE , ONLY : NAMBPL   ,NRDBRR   ,NRDBRD   ,NREVTOT  ,
     &            NDEVTOT  ,NDOBVA   ,NDEPEX   ,NDEPNE   ,CAMBPL
      USE YOMLEVSE , ONLY : NSTDPL   ,NLLNVA   ,NLLNDA   ,NVCOUN   ,
     &            NVPOIN   ,RSTDPL   ,GVDIST

      IMPLICIT LOGICAL (L)


!     ------------------------------------------------------------------

!*          1.   LEVEL SELECTION TABLES AND COUNTERS
!                -----------------------------------

      WRITE(NULOUT,'('' SUALSCRE PRINTOUTS '')')

      ALLOCATE(NVCOUN(NSTDPL,NLLNVA))
      WRITE(NULOUT,9990) 'NVCOUN   ',SIZE(NVCOUN   ),SHAPE(NVCOUN   )

      ALLOCATE(NVPOIN(NSTDPL,NLLNVA,NLLNDA,4))
      WRITE(NULOUT,9990) 'NVPOIN   ',SIZE(NVPOIN   ),SHAPE(NVPOIN   )

      ALLOCATE(GVDIST(NSTDPL,NLLNVA,NLLNDA))
      WRITE(NULOUT,9990) 'GVDIST   ',SIZE(GVDIST   ),SHAPE(GVDIST   )

      ALLOCATE(RSTDPL(NSTDPL))
      WRITE(NULOUT,9990) 'RSTDPL   ',SIZE(RSTDPL   ),SHAPE(RSTDPL   )

!     ------------------------------------------------------------------

!*          2.   TABLES FOR MOVING PLATFORM CHECK (DONE IN GLOBA)
!                --------------------------------

      ALLOCATE(CAMBPL(NAMBPL))
      WRITE(NULOUT,9990) 'CAMBPL   ',SIZE(CAMBPL   ),SHAPE(CAMBPL   )

!     ------------------------------------------------------------------

!*          3.   TABLES FOR SCREENING STATISTICS
!                -------------------------------

      ALLOCATE(NRDBRR(10,5))
      WRITE(NULOUT,9990) 'NRDBRR   ',SIZE(NRDBRR   ),SHAPE(NRDBRR   )

      ALLOCATE(NRDBRD(10,5))
      WRITE(NULOUT,9990) 'NRDBRD   ',SIZE(NRDBRD   ),SHAPE(NRDBRD   )

      ALLOCATE(NREVTOT(10,32))
      WRITE(NULOUT,9990) 'NREVTOT  ',SIZE(NREVTOT  ),SHAPE(NREVTOT  )

      ALLOCATE(NDEVTOT(10,32))
      WRITE(NULOUT,9990) 'NDEVTOT  ',SIZE(NDEVTOT  ),SHAPE(NDEVTOT  )

      ALLOCATE(NDOBVA(10,130))
      WRITE(NULOUT,9990) 'NDOBVA   ',SIZE(NDOBVA   ),SHAPE(NDOBVA   )

      ALLOCATE(NDEPEX(10,130))
      WRITE(NULOUT,9990) 'NDEPEX   ',SIZE(NDEPEX   ),SHAPE(NDEPEX   )

      ALLOCATE(NDEPNE(10,130))
      WRITE(NULOUT,9990) 'NDEPNE   ',SIZE(NDEPNE   ),SHAPE(NDEPNE   )

!     ------------------------------------------------------------------

!*          4.   RETURN
!                ------

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
      RETURN
      END SUBROUTINE SUALSCRE
