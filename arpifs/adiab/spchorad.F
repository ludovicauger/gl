      SUBROUTINE SPCHORAD(CDCONF,KM,KSTA,KEND,PSPVOR,PSPDIV,PSPT,
     &                    PSPQ,PSPSV,PSPSP,PSPAUX,PSPTALLG)


      USE YOMMP    , ONLY : MYSETB   ,NPTRLL
      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFTHER   ,NFPASS   ,
     &            NSMAX    ,NUMP     ,LGPQ
      USE YOMCT0   , ONLY : NCONF    ,NOPGMR   ,NPROCB   ,LMESSP
      USE YOMDYN   , ONLY : RDIVOR   ,RDIDIV   ,RDITG    ,RDIQ     ,
     &            RDISV    ,RDISP    ,RCORDIT  ,RDHU     ,TDT      ,
     &            LFREIN
      USE YOMLAP   , ONLY : NASM0    ,NVALUE   ,MYMS     ,NSE0     ,
     &            RLAPDI   ,RLAPIN
      USE YOMNMIA  , ONLY : LNMIRQ
      USE YOMVAR   , ONLY : LJC
      USE YOMJG    , ONLY : LFGNMI
      USE YOMNUD   , ONLY : LNUDG

#ifdef DOC

!**** *SPCHORAD* - HORIZONTAL SPECTRAL SPACE COMPUTATIONS - ADJOINT

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SPCHORAD(..)

!        Explicit arguments :  CDCONF  - configuration (see doc.)
!        --------------------  KM      - Zonal wavenumber 
!                              KSTA    - First column processed
!                              KEND    - Last columns processed
!                              PSPVOR - Vorticity columns
!                              PSPDIV - Divergence columns
!                              PSPT   - Temperature columns
!                              PSPQ   - Humidity columns
!                              PSPSV  - Passive Scalar columns
!                              PSPSP  - Surface Pressure
!                              PSPAUX - Auxiliary Fields
!                              PSPTALLG - Temperature for all levels


!     Method.
!     -------
!      SPCHORAD  works in the "normal" spectral domain where a
!                given processor owns NFLEVL levels and NSPEC2
!                spectral coefficients. NSPEC2 depends on MYSETA only,
!                and NFLEVL depends on MYSETB only

!     Externals.
!     ----------
!        MXTURHD

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original   : 96-12-12  Based on spcad.F and spcdm.F plus 
!                               modifications by J.Latour

!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

      CHARACTER*1,INTENT(IN) :: CDCONF
      INTEGER,INTENT(IN)     :: KM,KSTA,KEND
      REAL,INTENT(INOUT)     :: PSPVOR(:,:)
      REAL,INTENT(INOUT)     :: PSPDIV(:,:)
      REAL,INTENT(INOUT)     :: PSPT  (:,:)
      REAL,INTENT(INOUT)     :: PSPQ  (:,:)
      REAL,INTENT(INOUT)     :: PSPSV (:,:,:)
      REAL,INTENT(INOUT)     :: PSPSP (:)
      REAL,INTENT(INOUT)     :: PSPAUX(:,:,:)
      REAL,INTENT(IN)        :: PSPTALLG(:,:)
! === END OF INTERFACE BLOCK ===

      REAL ZSPX(NFLEVL*(2+NFTHER+NFPASS)+1,0:NSMAX,2)
      REAL ZSPY(NFLEVL*(2+NFTHER+NFPASS)+1,0:NSMAX,2)
      REAL,ALLOCATABLE :: ZSPXTG(:,:,:,:)

! ---------------------------------------------------------------

!  ILEV0 is the ordinal of the first level for this processor
!  in the interval 1:NFLEVG

      ILEV0=NPTRLL(MYSETB) - 1

!  The use of NVALUE must match the definition in sulap.F
!  NVALUE is the value of N for the index given (1:NSPEC2)

! ---------------------------------------------------------------

      IF (NCONF.EQ.1.OR.NCONF.EQ.101.OR.(NCONF.EQ.151.AND.LNMIRQ)
     &   .OR.(NCONF.EQ.151.AND.LJC).OR.(NCONF/100.EQ.1.AND.LFGNMI)
     &   .OR.NCONF.EQ.131.OR.NCONF.EQ.301.OR.NCONF.EQ.401
     &   .OR.NCONF.EQ.501.OR.NCONF.EQ.601.OR.NCONF.EQ.801)THEN

        IF (CDCONF.EQ.'A'.OR.CDCONF.EQ.'I') THEN


!     ------------------------------------------------------------------

!*       3     NUDGING.
!              --------

          IF (CDCONF.EQ.'A'.AND.LNUDG) THEN
            CALL ABOR1('SPCHORAD: NO ADJOINT OF NUDGING' )
          ENDIF

!*       3.    HORIZONTAL DIFFUSION ON WORK SPHERE.
!              ------------------------------------

          IF (CDCONF.EQ.'A') THEN

            IF (NOPGMR.EQ.0.OR.NOPGMR.EQ.4) THEN

!           3.1  Horizontal diffusion on work sphere.

              DO JVAR=1,NFPASS
                DO JLEV=1,NFLEVL
                  DO JSP=KSTA,KEND
                    PSPSV(JLEV,JSP,JVAR)=PSPSV(JLEV,JSP,JVAR)
     &               /(1.+TDT*RDISV(JLEV,NVALUE(JSP)))
                  ENDDO
                ENDDO
              ENDDO

              DO JSP=KSTA,KEND
                PSPSP(JSP)=PSPSP(JSP)/(1.+TDT*RDISP(NVALUE(JSP)))
              ENDDO

!             In the case NPROCB.GT.1 we must have all the tempe-
!             ratures from all levels for all NSPEC2 spectral 
!             coefficients available (they are stored in PSPTALLG)

              DO JLEVG=1,NFLEVG
                DO JSP=KSTA,KEND
                  IN=NVALUE(JSP)
                  IF (NPROCB.GT.1) THEN
                    PSPSP(JSP)=PSPSP(JSP)
     &              +RCORDIT(JLEVG)*PSPTALLG(JLEVG,JSP)*TDT*
     &              RDITG(JLEVG,IN)/(1.+TDT*RDITG(JLEVG,IN))
                  ELSE
                    PSPSP(JSP)=PSPSP(JSP)
     &              +RCORDIT(JLEVG)*PSPT(JLEVG,JSP)*TDT*
     &              RDITG(JLEVG,IN)/(1.+TDT*RDITG(JLEVG,IN))
                  ENDIF
                ENDDO
              ENDDO

              DO JLEV=1,NFLEVL
                DO JSP=KSTA,KEND
                  IN=NVALUE(JSP)
                  PSPVOR(JLEV,JSP)=PSPVOR(JLEV,JSP)
     &            /(1.+TDT*RDIVOR(JLEV,IN))
                  PSPDIV(JLEV,JSP)=PSPDIV(JLEV,JSP)
     &            /(1.+TDT*RDIDIV(JLEV,IN))
                  PSPT(JLEV,JSP)=PSPT(JLEV,JSP)
     &            /(1.+TDT*RDITG(ILEV0+JLEV,IN))
                  IF(.NOT.LGPQ) THEN
                    PSPQ(JLEV,JSP)=PSPQ(JLEV,JSP)
     &              /(1.+TDT*RDIQ(JLEV,IN))
                  ENDIF
                ENDDO
              ENDDO

            ELSEIF (NOPGMR.EQ.2) THEN

              IF (NPROCB.GT.1) ALLOCATE (ZSPXTG(NFLEVG,0:NSMAX,2,NUMP))

              ILL=NFLEVL*(2+NFTHER+NFPASS)+1

! Trick to be able to use the same code with and without Message Passing
! If LMESSP all waves are treated in this call to spchor.F
! If LMESSP=.F. only KM is treated, to allow for Macro-tasking over M

              IF (LMESSP) THEN
                INUMPCAL=NUMP
              ELSE
                INUMPCAL=1
              ENDIF

              ZSPX(:,:,:)=0.
              ZSPY(:,:,:)=0.

              DO JMLOC=1,INUMPCAL

                IF (LMESSP) THEN
                  IM=MYMS(JMLOC)
                ELSE
                  IM=KM
                ENDIF


!               4.2  Unified horizontal diffusion scheme.

                DO JN=IM,NSMAX
                  JSE=NASM0(IM)+2*(JN-IM)
                  ZSPY(ILL,JN,1)=PSPSP(JSE  )
                  ZSPY(ILL,JN,2)=PSPSP(JSE+1)
                ENDDO

                DO JVAR=1,NFPASS
                  IL=NFLEVL*(2+NFTHER+JVAR-1)
                  DO JLEV=1,NFLEVL
                    DO JN=IM,NSMAX
                      JSE=NASM0(IM)+2*(JN-IM)
                      ZSPY(JLEV+IL,JN,1)=PSPSV(JLEV,JSE  ,JVAR)
                      ZSPY(JLEV+IL,JN,2)=PSPSV(JLEV,JSE+1,JVAR)
                    ENDDO
                  ENDDO
                ENDDO

                DO JN=IM,NSMAX
                  JSE=NASM0(IM)+2*(JN-IM)
                  ZLAPDI=RLAPDI(NVALUE(JSE))
                  DO JLEV=1,NFLEVL
                    ZSPY(JLEV          ,JN,1)=PSPVOR(JLEV,JSE  )*ZLAPDI
                    ZSPY(JLEV          ,JN,2)=PSPVOR(JLEV,JSE+1)*ZLAPDI
                    ZSPY(JLEV +  NFLEVL,JN,1)=PSPDIV(JLEV,JSE  )*ZLAPDI
                    ZSPY(JLEV +  NFLEVL,JN,2)=PSPDIV(JLEV,JSE+1)*ZLAPDI
                    ZSPY(JLEV +2*NFLEVL,JN,1)=PSPT  (JLEV,JSE  )
                    ZSPY(JLEV +2*NFLEVL,JN,2)=PSPT  (JLEV,JSE+1)
                    IF (.NOT.LGPQ) THEN
                      ZSPY(JLEV+3*NFLEVL,JN,1)=PSPQ  (JLEV,JSE  )
                      ZSPY(JLEV+3*NFLEVL,JN,2)=PSPQ  (JLEV,JSE+1)
                    ENDIF
                  ENDDO

!                 Also in the case NPROCB.GT.1 we have to use the tempe-
!                 ratures from all levels for all coefficients (PSPTALLG)

                  DO JLEVG=1,NFLEVG
                    IF (NPROCB.GT.1) THEN
                      ZSPY(ILL,JN,1)=ZSPY(ILL,JN,1)
     &                  +RCORDIT(JLEVG)*PSPTALLG(JLEVG,JSE  )
                      ZSPY(ILL,JN,2)=ZSPY(ILL,JN,2)
     &                  +RCORDIT(JLEVG)*PSPTALLG(JLEVG,JSE+1)
                    ELSE 
                      ZSPY(ILL,JN,1)=ZSPY(ILL,JN,1)
     &                  +RCORDIT(JLEVG)*PSPT(JLEVG,JSE  )
                      ZSPY(ILL,JN,2)=ZSPY(ILL,JN,2)
     &                  +RCORDIT(JLEVG)*PSPT(JLEVG,JSE+1)
                    ENDIF
                  ENDDO
                ENDDO

                IS0=NSE0(IM)
                CALL MXTURHD(NSMAX+1-IM,ILL,ILL,3,.TRUE.,
     &               RDHU(1,IS0+1,1),RDHU(1,IS0+1,4),RDHU(1,IS0+1,5),
     &               ZSPY(1,IM,1),ZSPX(1,IM,1))
                CALL MXTURHD(NSMAX+1-IM,ILL,ILL,2,.FALSE.,
     &               RDHU(1,IS0+1,1),RDHU(1,IS0+1,2),RDHU(1,IS0+1,3),
     &               ZSPY(1,IM,1),ZSPX(1,IM,1))


                IF (IM.GT.0) THEN
                  CALL MXTURHD(NSMAX+1-IM,ILL,ILL,3,.TRUE.,
     &               RDHU(1,IS0+1,1),RDHU(1,IS0+1,4),RDHU(1,IS0+1,5),
     &               ZSPY(1,IM,2),ZSPX(1,IM,2))
                  CALL MXTURHD(NSMAX+1-IM,ILL,ILL,2,.FALSE.,
     &               RDHU(1,IS0+1,1),RDHU(1,IS0+1,2),RDHU(1,IS0+1,3),
     &               ZSPY(1,IM,2),ZSPX(1,IM,2))
                ENDIF

                IF (NPROCB.GT.1) THEN

!                 Store local diffused temperature values. After the 
!                 loop they are communicated to build up global version

                  ZSPXTG(ILEV0+1:ILEV0+NFLEVL,:,:,JMLOC)=
     &               ZSPX(2*NFLEVL+1:3*NFLEVL,:,:)
                ENDIF

                DO JN=IM,NSMAX
                  JSE=NASM0(IM)+2*(JN-IM)
                  PSPSP(JSE  )=ZSPX(ILL,JN,1)
                  PSPSP(JSE+1)=ZSPX(ILL,JN,2)
                ENDDO

                DO JVAR=1,NFPASS
                  IL=NFLEVL*(2+NFTHER+JVAR-1)
                  DO JN=IM,NSMAX
                    JSE=NASM0(IM)+2*(JN-IM)
                    DO JLEV=1,NFLEVL
                      PSPSV(JLEV,JSE  ,JVAR)=ZSPX(JLEV+IL,JN,1)
                      PSPSV(JLEV,JSE+1,JVAR)=ZSPX(JLEV+IL,JN,2)
                    ENDDO
                  ENDDO
                ENDDO

                DO JN=IM,NSMAX
                  JSE=NASM0(IM)+2*(JN-IM)
                  ZLAPIN=RLAPIN(JN)
                  IF (NPROCB.EQ.1) THEN
                    DO JLEVL=1,NFLEVL
                      PSPSP(JSE  )=PSPSP(JSE  )
     &                  -RCORDIT(JLEVL)*ZSPX(JLEVL+2*NFLEVL,JN,1)
                      PSPSP(JSE+1)=PSPSP(JSE+1)
     &                  -RCORDIT(JLEVL)*ZSPX(JLEVL+2*NFLEVL,JN,2)
                    ENDDO
                  ENDIF
                  DO JLEV=1,NFLEVL
                    PSPVOR(JLEV,JSE  )=ZSPX(JLEV         ,JN,1)*ZLAPIN
                    PSPVOR(JLEV,JSE+1)=ZSPX(JLEV         ,JN,2)*ZLAPIN
                    PSPDIV(JLEV,JSE  )=ZSPX(JLEV+  NFLEVL,JN,1)*ZLAPIN
                    PSPDIV(JLEV,JSE+1)=ZSPX(JLEV+  NFLEVL,JN,2)*ZLAPIN
                    PSPT  (JLEV,JSE  )=ZSPX(JLEV+2*NFLEVL,JN,1)
                    PSPT  (JLEV,JSE+1)=ZSPX(JLEV+2*NFLEVL,JN,2)
                    IF(.NOT.LGPQ) THEN
                      PSPQ(JLEV,JSE  )=ZSPX(JLEV+3*NFLEVL,JN,1)
                      PSPQ(JLEV,JSE+1)=ZSPX(JLEV+3*NFLEVL,JN,2)
                    ENDIF
                  ENDDO
                ENDDO

              ENDDO

              IF (NPROCB.GT.1) THEN

!               Surface Pressure temperature update has been delayed
!               in order to reduce communication. First we gather all 
!               diffused temperature levels on all PE's within an A-set

                CALL GATHERT(ZSPXTG)
                DO JMLOC=1,INUMPCAL
                  IM=MYMS(JMLOC)
                  DO JN=IM,NSMAX
                    JSE=NASM0(IM)+2*(JN-IM)
                    ZLAPIN=RLAPIN(JN)
                    DO JLEVG=1,NFLEVG
                      PSPSP(JSE  )=PSPSP(JSE  )
     &                  -RCORDIT(JLEVG)*ZSPXTG(JLEVG,JN,1,JMLOC)
                      PSPSP(JSE+1)=PSPSP(JSE+1)
     &                  -RCORDIT(JLEVG)*ZSPXTG(JLEVG,JN,2,JMLOC)
                    ENDDO
                  ENDDO
                ENDDO
                DEALLOCATE (ZSPXTG)
              ENDIF

            ENDIF

          ENDIF

        ENDIF

!     ------------------------------------------------------------------

!*       2.    SPECIAL ENHANCED HORIZONTAL DIFFUSION.
!              --------------------------------------

        IF (LFREIN) THEN
          CALL ABOR1('SPCDM : LFREIN not implemented for adjoint')

!         DO JLEV=1,NFLEVL
!           ILEVG=ILEV0+JLEV
!           DO JSP=KSTA,KEND
!             IN=NVALUE(JSP)
!             ZCFL=ABS(TDT*0.5)*SQRT(ABS(RLAPDI(IN)))*VMAX(JLEV)
!             ZFACFR= 1./(1.+RFREIN*MAX(0.,ZCFL-FLCCRI))
!             PSPVOR(JLEV,JSP)=PSPVOR(JLEV,JSP)*ZFACFR
!             PSPDIV(JLEV,JSP)=PSPDIV(JLEV,JSP)*ZFACFR
!             PSPT  (JLEV,JSP)=(PSPT (JLEV,JSP)+RCORDIT(ILEVG)*
!    &           PSPSP(JSP)*RFREIN*MAX(0.,ZCFL-FLCCRI))*ZFACFR
!             IF(.NOT.LGPQ) THEN
!               PSPQ(JLEV,JSP)=PSPQ(JLEV,JSP)*ZFACFR
!             ENDIF
!           ENDDO
!         ENDDO

!         DO JVAR=1,NFPASS
!           DO JLEV=1,NFLEVL
!             DO JSP=KSTA,KEND
!               IN=NVALUE(JSP)
!               ZCFL=ABS(TDT*0.5)*SQRT(ABS(RLAPDI(IN)))*VMAX(JLEV)
!               ZFACFR= 1./(1.+RFREIN*MAX(0.,ZCFL-FLCCRI))
!               PSPSV(JLEV,JSP,JVAR)=PSPSV(JLEV,JSP,JVAR)*ZFACFR
!             ENDDO
!           ENDDO
!         ENDDO

        ENDIF

!     ------------------------------------------------------------------

!*      4.   SMOOTHING OF AUX FIELDS FOR LINEAR GRID CASE.
!              --------------------------------------------

        IF (CDCONF.EQ.'F') THEN
          CALL ABOR1('SPCHORAD: ADJOINT OF LINEAR GRID FILTERING' //
     &               ' NOT IMPLEMENTED')
        ENDIF

      ENDIF



      RETURN

      END SUBROUTINE SPCHORAD
