      SUBROUTINE SUALGES

!      SUALGES - Allocate arrays used in computation of first guess constraint.

!     Purpose: Allocate background-related arrays for Jb and for Canari OI.
!     -------

!     Interface: called from SU0YOMB
!     ---------

!     Author: BILL HECKLEY 90-07-04
!     ------

!     Modifications:
!     -------------
!     PATRICK MOLL  LE 28/01/91
!     BILL HECKLEY      3/06/91  - VERTICAL CORRELATIONS
!     BILL HECKLEY     19/02/92  - Introduce mass field P and
!                                  eigenvectors of vertical correlations
!     BILL HECKLEY     17/03/93  - Arrays for defining error correlations
!     Erik Andersson   06/07/93  - Non-separable structure functions
!     L Isaksen        05/05/96  - Adapted for Message Passing
!     John Derber      96/07/05  - implement statistical balance arrays
!     John Derber      96/08/27  - implement (T,ps) covariances
!     Elias Holm       97/10/29  - include ozone
!     F. Taillefer     97/10/09  - add 1D-hor array for sigma guess in CANARI
!     ------------------------------------------------------------------

      USE PARDIMG  , ONLY : JPFGSP
      USE YOMGEM   , ONLY : NBDYSZ
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NCONF    ,LCANARI  ,LSIMOB   
      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,NSPEC2   ,NCMAX
     &             ,LSPO3
      USE YOMDIMO  , ONLY : NOBTOT
      USE YOMJG    , ONLY : LMOCV    ,LSTABAL  ,LJBENER  ,SIBI     ,
     &            FP2TPS   ,FGSCNM   ,FGTVR    ,FGEDVNS  ,FGEGVNS  ,
     &            FGEDVNU  ,FGEGVNU  ,FGEDVND  ,FGEGVND  ,FGEDVNQ  ,
     &            FGEGVNQ  ,FGEDVNO3 ,FGEGVNO3 ,EPSBALM  ,EPSBALW  ,
     &            FGSPR    ,FCEMN    ,FCEIMN   ,FGMWNE   ,STPS     ,
     &            SDIV     ,SO3      ,BFACT1   ,BFACT2   ,NOFCEF
      USE QASSET   , ONLY : ESIG

      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------
!     1. Allocate arrays for variational background constraint Jb
!        --------------------------------------------------------

      IF( (ABS(NCONF)/100.EQ.1 .AND..NOT.LSIMOB)
     &       .OR.NCONF/100.EQ.6 )  THEN

!         1.1 Inverse of diagonal horizontal correlation spectrum
        IF (LSPO3) THEN
          ALLOCATE(FGSCNM(6*NFLEVG+1,0:NCMAX))
        ELSE
          ALLOCATE(FGSCNM(5*NFLEVG+1,0:NCMAX))
        ENDIF
        WRITE(NULOUT,9990) 'FGSCNM   ',SIZE(FGSCNM),SHAPE(FGSCNM)

!         1.2 Inverse square root of non-separable vertical error correls
!             Vorticity, unbalanced mass, divergence, specific humidity.

        ALLOCATE(FGEDVNS(NFLEVG,NFLEVG,0:NSMAX))
        ALLOCATE(FGEGVNS(NFLEVG,0:NSMAX))
        ALLOCATE(FGEDVND(NFLEVG,NFLEVG,0:NSMAX))
        ALLOCATE(FGEGVND(NFLEVG,0:NSMAX))
        ALLOCATE(FGEDVNQ(NFLEVG,NFLEVG,0:NSMAX))
        ALLOCATE(FGEGVNQ(NFLEVG,0:NSMAX))
        IF (LSTABAL.OR.LJBENER) THEN
          ALLOCATE(FGEDVNU(NFLEVG+1,NFLEVG+1,0:NSMAX))
          ALLOCATE(FGEGVNU(NFLEVG+1,0:NSMAX))
        ELSE
          ALLOCATE(FGEDVNU(NFLEVG,NFLEVG,0:NSMAX))
          ALLOCATE(FGEGVNU(NFLEVG,0:NSMAX))
        ENDIF
        IF (LSPO3) THEN
          ALLOCATE(FGEDVNO3(NFLEVG,NFLEVG,0:NSMAX))
          ALLOCATE(FGEGVNO3(NFLEVG,0:NSMAX))
        ENDIF

        WRITE(NULOUT,9990) 'FGEDVNS  ',SIZE(FGEDVNS ),SHAPE(FGEDVNS )
        WRITE(NULOUT,9990) 'FGEGVNS  ',SIZE(FGEGVNS ),SHAPE(FGEGVNS )
        WRITE(NULOUT,9990) 'FGEDVNU  ',SIZE(FGEDVNU ),SHAPE(FGEDVNU )
        WRITE(NULOUT,9990) 'FGEGVNU  ',SIZE(FGEGVNU ),SHAPE(FGEGVNU )
        WRITE(NULOUT,9990) 'FGEDVND  ',SIZE(FGEDVND ),SHAPE(FGEDVND )
        WRITE(NULOUT,9990) 'FGEGVND  ',SIZE(FGEGVND ),SHAPE(FGEGVND )
        WRITE(NULOUT,9990) 'FGEDVNQ  ',SIZE(FGEDVNQ ),SHAPE(FGEDVNQ )
        WRITE(NULOUT,9990) 'FGEGVNQ  ',SIZE(FGEGVNQ ),SHAPE(FGEGVNQ )
        WRITE(NULOUT,9990) 'FGEDVNO3 ',SIZE(FGEDVNO3),SHAPE(FGEDVNO3)
        WRITE(NULOUT,9990) 'FGEGVNO3 ',SIZE(FGEGVNO3),SHAPE(FGEGVNO3)

!         1.3 Definition of the standard errors

        IF (LSPO3) THEN
          ALLOCATE(FCEMN(NFLEVG,8))
        ELSE
          ALLOCATE(FCEMN(NFLEVG,7))
        ENDIF
        WRITE(NULOUT,9990) 'FCEMN    ',SIZE(FCEMN),SHAPE(FCEMN)
        ALLOCATE(FCEIMN(NOFCEF))
        WRITE(NULOUT,9990) 'FCEIMN   ',SIZE(FCEIMN),SHAPE(FCEIMN)

!         Mass weighted, normalized fc errors, from OI
        IF(LMOCV) WRITE(NULOUT,*) '  Jb vertical mod Cv operators',
     &           ' will be allocated later in SUJBMOD'
        ALLOCATE(FGMWNE(NBDYSZ))
        WRITE(NULOUT,9990) 'FGMWNE   ',SIZE(FGMWNE),SHAPE(FGMWNE)

!         1.4 Definition of the balance constraint

        IF (LSTABAL.OR.LJBENER) THEN
          ALLOCATE(STPS(NFLEVG+1,2*NFLEVG,0:NSMAX))
          ALLOCATE(SDIV(NFLEVG,NFLEVG,0:NSMAX))
          IF (LSPO3) ALLOCATE(SO3(NFLEVG,NFLEVG,0:NSMAX))
          ALLOCATE(BFACT1(NSPEC2))
          ALLOCATE(BFACT2(NSPEC2))
          WRITE(NULOUT,9990) 'STPS     ',SIZE(STPS)  ,SHAPE(STPS)
          WRITE(NULOUT,9990) 'SDIV     ',SIZE(SDIV)  ,SHAPE(SDIV)
          WRITE(NULOUT,9990) 'SO3      ',SIZE(SO3)   ,SHAPE(SO3)
          WRITE(NULOUT,9990) 'BFACT1   ',SIZE(BFACT1),SHAPE(BFACT1)
          WRITE(NULOUT,9990) 'BFACT2   ',SIZE(BFACT2),SHAPE(BFACT2)
        ELSE
          ALLOCATE(EPSBALM(0:NSMAX))
          ALLOCATE(EPSBALW(0:NSMAX))
          WRITE(NULOUT,9990) 'EPSBALM  ',SIZE(EPSBALM),SHAPE(EPSBALM)
          WRITE(NULOUT,9990) 'EPSBALW  ',SIZE(EPSBALW),SHAPE(EPSBALW)
        ENDIF

!          1.5 Miscellaneous

!             Pseudo inversion of (T,ps)->P operator
        IF (.NOT.(LSTABAL.OR.LJBENER)) THEN
          ALLOCATE(SIBI(NFLEVG,NFLEVG))
          WRITE(NULOUT,9990) 'SIBI     ',SIZE(SIBI),SHAPE(SIBI)
          ALLOCATE(FP2TPS(NFLEVG+1,NFLEVG,0:NSMAX))
          WRITE(NULOUT,9990) 'FP2TPS   ',SIZE(FP2TPS),SHAPE(FP2TPS)
        ENDIF
!             Unidentified arrays - clean them or comment them please
        ALLOCATE(FGTVR(NFLEVG))
        WRITE(NULOUT,9990) 'FGTVR    ',SIZE(FGTVR),SHAPE(FGTVR)
        ALLOCATE(FGSPR(JPFGSP))
        WRITE(NULOUT,9990) 'FGSPR    ',SIZE(FGSPR),SHAPE(FGSPR)

      ENDIF

!     ------------------------------------------------------------------
!     2. Allocate arrays for background in French OI Canari
!        --------------------------------------------------

      IF ( LCANARI ) THEN
        ALLOCATE(ESIG (NFLEVG*2+1,NBDYSZ))
        WRITE(NULOUT,9990) 'ESIG     ',SIZE(ESIG),SHAPE(ESIG)
      ELSE
        ALLOCATE(ESIG(0,0))
      ENDIF

!     ------------------------------------------------------------------
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE SUALGES
