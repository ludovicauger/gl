      SUBROUTINE ERELSPE ( KPDG, POCE, PREL, PSPCM )

#ifdef DOC
!**** *ERELSPE*

!     PURPOSE.
!     --------

!        This routine calculates a spectral orography from an orography on
!     a grid. The new orography minimizes a cost function which is not
!     uniform over the region.

!**   INTERFACE.
!     ----------

!    *CALL* *ERELSPE ( KPDG, POCE, PREL, PSPCM )*

!       *KPDG*        - Number of grid points
!       *PREL*        - Orography (Input/Output)
!       *POCE*        - Fraction of ocean
!       *PSPCM*       - Threshold used to define ocean on the grid

!     METHOD.
!     -------

!        The function to minimize is the weighted average of the square
!     differences between the actual (grid point) and the spectrally
!     expanded orography.
!        This routine calls the minimization subroutine *M1QN3* which uses
!     the gradient of the function with respect to the spectral coefficients.

!     EXTERNALS.
!     ----------

!        INIPZ
!        SIMREL
!        APLM1G
!        ESPEREESM
!        EREESPESM

!     AUTHOR.
!     -------

!        P. Le Moigne :  95/02/28

!     MODIFICATIONS.
!     --------------

!        L. Gerard, 970617 : reactivation pour AL06
!        D. Giard , 980122 : updating, debugging
!        P. Le Moigne , 980929 : minimization parallelized.

#endif

      USE YOMLUN   , ONLY : NULOUT
      USE PTRSPOR  , ONLY : XRNM     ,XSNM     ,XREV
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NDLSM    ,NDGUN    ,NDGUX    ,NDLUN    ,NDLUX    ,
     &            NSEFRE   ,NSPEC2
      USE YEMGEO   , ONLY : LBIPX    ,LBIPY
      USE YOMGEM   , ONLY : NSTAGP
      USE YOMLAP   , ONLY : NSPINDX
      USE YOM_DISTRIBUTED_VECTORS

      IMPLICIT LOGICAL(L)

      REAL POCE(KPDG),PREL(KPDG)
      REAL ZRNM(NSPEC2),ZWP(0:NDLSM,NDGSA:NDGEN)
      TYPE (DISTRIBUTED_VECTOR) :: ZXRNM,ZXSNM

!     ------------------------------------------------------------------

!*    1. DEFINING THE ACTUAL OROGRAPHY.
!        ------------------------------

      DO JJ=NDGSA,NDGEN
        DO J=0,NDLSM
          ZWP(J,JJ)= 0.
        ENDDO
      ENDDO

!*    SET OROGRAPHY OVER C U I DOMAIN

      INDIC=0
      DO JY=NDGUN,NDGUX
        DO JX=NDLUN,NDLUX
          INDIC=INDIC + 1
          ZWP(JX+NDLUN-1,JY+NDGUN-1)=PREL(INDIC)
        ENDDO
      ENDDO

!*    BIPERIODICIZATION OF OROGRAPHY

      CALL ETIBIHI(NDLUN,NDLON,NDGUN,NDGL,1,NDLUX,NDGUX,0,NDLSM,
     &             NDGSA,NDGEN,ZWP,LBIPX,LBIPY,NULOUT)
      DO JY=1,NDGL
        DO JX=1,NDLON
          XREV(JX+NSTAGP(JY))=ZWP(JX+NDLUN-1,JY+NDGUN-1)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*    2. DEFINING THE WEIGHTS
!        --------------------

      CALL INIPZ(POCE,PSPCM,KPDG)

!     ------------------------------------------------------------------

!*    3. OPTIMIZING THE SPECTRAL OROGRAPHY
!        ---------------------------------

!*    COMPUTE SPECTRAL COEFFICIENTS FOR OROGRAPHY

      CALL EREESPESM(1,1,ZRNM,XREV)

      DO JS=1,NSEFRE
        XRNM(JS)=ZRNM(NSPINDX(JS))
      ENDDO

!     RENEW OROGRAPHY FOR C U I DOMAIN

      INDIC=0
      DO JY=NDGUN,NDGUX
        DO JX=NDLUN,NDLUX
          INDIC=INDIC + 1
          ZWP(JX+NDLUN-1,JY+NDGUN-1)=PREL(INDIC)
        ENDDO
      ENDDO

!*    BIPERIODICIZATION OF OROGRAPHY

      CALL ETIBIHI(NDLUN,NDLON,NDGUN,NDGL,1,NDLUX,NDGUX,0,NDLSM,
     &             NDGSA,NDGEN,ZWP,LBIPX,LBIPY,NULOUT)

      DO JY=1,NDGL
        DO JX=1,NDLON
          XREV(JX+NSTAGP(JY))=ZWP(JX+NDLUN-1,JY+NDGUN-1)
        ENDDO
      ENDDO

!*    CALCULATION OF THE FUNCTION FOR THE INITIAL ARGUMENT

      ZF  = 0.
      IBID= 0
      CALL ALLOCATE_VECTOR(ZXRNM,NSEFRE)
      CALL ALLOCATE_VECTOR(ZXSNM,NSEFRE)
      ZXRNM%LOCAL(:)=XRNM(ZXRNM%LOCAL_START:ZXRNM%LOCAL_END)
      ZXSNM%LOCAL(:)=XSNM(ZXSNM%LOCAL_START:ZXSNM%LOCAL_END)
      CALL SIMREL(IBID,NSEFRE,ZXRNM,ZF,ZXSNM,0)
      XRNM(:)=ZXRNM
      XSNM(:)=ZXSNM
      CALL DEALLOCATE_VECTOR(ZXRNM)
      CALL DEALLOCATE_VECTOR(ZXSNM)

      WRITE(NULOUT,9001 ) ZF
 9001 FORMAT(' INITIAL VALUE ',E12.5)

!*    MINIMISATION

      ZRXMIN = 3.E-5
      ZDF1   = ZF
      IMODE  = 0
      ITERMAX= 600
      IRZ= 4*NSEFRE + NSEFRE*(NSEFRE+1)/2 + 1000
      IF (IRZ.GT.1000000 ) IRZ= 6*NSEFRE + 1000

      CALL APLM1G(ZF,ZRXMIN,ZDF1,IMODE,ITERMAX,IRZ)

!*    RETURN TO GRID-POINT SPACE

      DO JS=1,NSEFRE
        ZRNM(NSPINDX(JS))=XRNM(JS)
      ENDDO

      CALL ESPEREESM (1,1,ZRNM,XREV)

      INDIC=0
      DO JY=NDGUN,NDGUX
        DO JX=NDLUN,NDLUX
          INDIC=INDIC + 1
          PREL(INDIC)=XREV(JX+NSTAGP(JY)) 
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE ERELSPE
