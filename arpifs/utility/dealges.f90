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
!        Modified 97-10-29 by E Holm   : Deallocation ozone included
!        Modified 98-06-25 by M. Siroka: deallocate ALADIN Jb arrays



      USE YOMJG    , ONLY : SIBI     ,FP2TPS   ,FGSCNM   ,FGTVR    ,
     &            FGEDVNS  ,FGEGVNS  ,FGEDVNU  ,FGEGVNU  ,FGEDVND  ,
     &            FGEGVND  ,FGEDVNQ  ,FGEGVNQ  ,FGEGVNO3 ,FGEDVNO3 ,
     &            EPSBALM  ,EPSBALW  ,FGSPR    ,FCEMN    ,FCEIMN   ,
     &            FGMWNE   ,STPS     ,SDIV     ,SO3      ,SHUM     ,
     &            BFACT1   ,BFACT2   ,BFACT
      USE QARBUR   , ONLY : EMMZ     ,EMMH     ,EMMST
      USE QASSET   , ONLY : ESIG


!-----------------------------------------------------------------------
!*        1.    DEALLOCATE
!               ----------

      IF (ALLOCATED(SIBI    )) DEALLOCATE(SIBI    )
      IF (ALLOCATED(FP2TPS  )) DEALLOCATE(FP2TPS  )
      IF (ALLOCATED(FGSCNM  )) DEALLOCATE(FGSCNM  )
      IF (ALLOCATED(FGTVR   )) DEALLOCATE(FGTVR   )
      IF (ALLOCATED(FGEDVNS )) DEALLOCATE(FGEDVNS )
      IF (ALLOCATED(FGEGVNS )) DEALLOCATE(FGEGVNS )
      IF (ALLOCATED(FGEDVNU )) DEALLOCATE(FGEDVNU )
      IF (ALLOCATED(FGEGVNU )) DEALLOCATE(FGEGVNU )
      IF (ALLOCATED(FGEDVND )) DEALLOCATE(FGEDVND )
      IF (ALLOCATED(FGEGVND )) DEALLOCATE(FGEGVND )
      IF (ALLOCATED(FGEDVNQ )) DEALLOCATE(FGEDVNQ )
      IF (ALLOCATED(FGEGVNQ )) DEALLOCATE(FGEGVNQ )
      IF (ALLOCATED(FGEDVNO3)) DEALLOCATE(FGEDVNO3)
      IF (ALLOCATED(FGEGVNO3)) DEALLOCATE(FGEGVNO3)
      IF (ALLOCATED(EPSBALM )) DEALLOCATE(EPSBALM )
      IF (ALLOCATED(EPSBALW )) DEALLOCATE(EPSBALW )
      IF (ALLOCATED(FGSPR   )) DEALLOCATE(FGSPR   )
      IF (ALLOCATED(FCEMN   )) DEALLOCATE(FCEMN   )
      IF (ALLOCATED(FGMWNE  )) DEALLOCATE(FGMWNE  )
      IF (ALLOCATED(ESIG    )) DEALLOCATE(ESIG    )
      IF (ALLOCATED(EMMZ    )) DEALLOCATE(EMMZ    )
      IF (ALLOCATED(EMMH    )) DEALLOCATE(EMMH    )
      IF (ALLOCATED(EMMST   )) DEALLOCATE(EMMST   )
      IF (ALLOCATED(FCEIMN  )) DEALLOCATE(FCEIMN  )
      IF (ALLOCATED(STPS    )) DEALLOCATE(STPS    )
      IF (ALLOCATED(SDIV    )) DEALLOCATE(SDIV    )
      IF (ALLOCATED(SHUM    )) DEALLOCATE(SHUM    )
      IF (ALLOCATED(SO3     )) DEALLOCATE(SO3     )
      IF (ALLOCATED(BFACT1  )) DEALLOCATE(BFACT1  )
      IF (ALLOCATED(BFACT2  )) DEALLOCATE(BFACT2  )
      IF (ALLOCATED(BFACT   )) DEALLOCATE(BFACT   )
      IF (ALLOCATED(ESIG )) DEALLOCATE(ESIG )

!-----------------------------------------------------------------------
      RETURN
      END SUBROUTINE DEALGES
