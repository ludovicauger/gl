      SUBROUTINE DEALNMI

!**** *DEALNMI* - Deallocate arrays used in normal mode calculations

!     Purpose.
!     -------
!           Deallocation of the arrays needed for normal mode initiali-
!           zation when they are no longer needed. Only done for 
!           NCONF/100.eq.0 (NCONF=1 or NCONF=2) where we use most memory.

!**   Interface.
!**   ---------
!**         DEALNMI is called from routine CNT3

!     Author.
!     -------
!        L.Isaksen  *ECMWF*

!     Modifications.
!     --------------
!        Original : 97-05-05


      USE YOMSPHB  , ONLY : SPHBUF   ,NSTASPHB
      USE YOMHOUB  , ONLY : HOUBUF   ,NSTAHOUB
      USE YOMNMIB  , ONLY : LTYPGR   ,LTYPDB   ,LTYPTD   ,FREQ     ,
     &            FREQ2
      USE YOMPINB  , ONLY : RPINBUF  ,NSTAPINB


!------------------------------------------------------

!*        1.    DEALLOCATE
!               ----------

      IF (ALLOCATED(SPHBUF)) DEALLOCATE(SPHBUF)
      IF (ALLOCATED(HOUBUF)) DEALLOCATE(HOUBUF)
      IF (ALLOCATED(NSTAPINB)) DEALLOCATE(NSTAPINB)
      IF (ALLOCATED(RPINBUF)) DEALLOCATE(RPINBUF)
      IF (ALLOCATED(NSTASPHB)) DEALLOCATE(NSTASPHB)
      IF (ALLOCATED(NSTAHOUB)) DEALLOCATE(NSTAHOUB)
      IF (ALLOCATED(FREQ)) DEALLOCATE(FREQ)
      IF (ALLOCATED(FREQ2)) DEALLOCATE(FREQ2)
      IF (ALLOCATED(LTYPDB)) DEALLOCATE(LTYPDB)
      IF (ALLOCATED(LTYPGR)) DEALLOCATE(LTYPGR)
      IF (ALLOCATED(LTYPGR)) DEALLOCATE(LTYPGR)
      IF (ALLOCATED(LTYPTD)) DEALLOCATE(LTYPTD)

      RETURN
      END SUBROUTINE DEALNMI
