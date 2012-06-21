      SUBROUTINE DEALGES

!**** *DEALGES* - Deallocate arrays used in computation of first guess
!****             constraint.

!     Purpose.
!     -------
!           Deallocation of the arrays needed for first guess constraint
!           and for CANARI OI.

!**   Interface.
!**   ---------
!**         DEALGES is called from routine FREEMEM

!     Author.
!     -------
!        R. El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 95-09-28
!        Modified JUN 1997 by K. YESSAD: add missing deallocations.


      USE YOMJG    , ONLY : SIBI     ,FP2TPS   ,FGSCNM   ,FGTVR    ,
     &            FGEDVNS  ,FGEGVNS  ,FGEDVNU  ,FGEGVNU  ,FGEDVND  ,
     &            FGEGVND  ,FGEDVNQ  ,FGEGVNQ  ,EPSBALM  ,EPSBALW  ,
     &            FGSPR    ,FCEMN    ,FCEIMN   ,FGMWNE   ,STPS     ,
     &            SDIV     ,BFACT1   ,BFACT2
      USE QARBUR   , ONLY : EMMZ     ,EMMH     ,EMMST
      USE QASSET   , ONLY : EPHI     ,EHU      ,ESST


!------------------------------------------------------

!*        1.    DEALLOCATE
!               ----------

      IF (ALLOCATED(SIBI)) DEALLOCATE(SIBI)
      IF (ALLOCATED(FP2TPS)) DEALLOCATE(FP2TPS)
      IF (ALLOCATED(FGSCNM)) DEALLOCATE(FGSCNM)
      IF (ALLOCATED(FGTVR)) DEALLOCATE(FGTVR)
      IF (ALLOCATED(FGEDVNS)) DEALLOCATE(FGEDVNS)
      IF (ALLOCATED(FGEGVNS)) DEALLOCATE(FGEGVNS)
      IF (ALLOCATED(FGEDVNU)) DEALLOCATE(FGEDVNU)
      IF (ALLOCATED(FGEGVNU)) DEALLOCATE(FGEGVNU)
      IF (ALLOCATED(FGEDVND)) DEALLOCATE(FGEDVND)
      IF (ALLOCATED(FGEGVND)) DEALLOCATE(FGEGVND)
      IF (ALLOCATED(FGEDVNQ)) DEALLOCATE(FGEDVNQ)
      IF (ALLOCATED(FGEGVNQ)) DEALLOCATE(FGEGVNQ)
      IF (ALLOCATED(EPSBALM)) DEALLOCATE(EPSBALM)
      IF (ALLOCATED(EPSBALW)) DEALLOCATE(EPSBALW)
      IF (ALLOCATED(FGSPR)) DEALLOCATE(FGSPR)
      IF (ALLOCATED(FCEMN)) DEALLOCATE(FCEMN)
      IF (ALLOCATED(FGMWNE)) DEALLOCATE(FGMWNE)
      IF (ALLOCATED(EPHI )) DEALLOCATE(EPHI )
      IF (ALLOCATED(EHU  )) DEALLOCATE(EHU  )
      IF (ALLOCATED(ESST )) DEALLOCATE(ESST )
      IF (ALLOCATED(EMMZ )) DEALLOCATE(EMMZ )
      IF (ALLOCATED(EMMH )) DEALLOCATE(EMMH )
      IF (ALLOCATED(EMMST)) DEALLOCATE(EMMST)
      IF (ALLOCATED(FCEIMN)) DEALLOCATE(FCEIMN)
      IF (ALLOCATED(STPS)) DEALLOCATE(STPS)
      IF (ALLOCATED(SDIV)) DEALLOCATE(SDIV)
      IF (ALLOCATED(BFACT1)) DEALLOCATE(BFACT1)
      IF (ALLOCATED(BFACT2)) DEALLOCATE(BFACT2)


      RETURN
      END SUBROUTINE DEALGES
