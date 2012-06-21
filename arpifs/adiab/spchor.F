      SUBROUTINE SPCHOR(CDCONF,KM,KSTA,KEND,PSPVOR,PSPDIV,PSPT,
     &                  PSPQ,PSPSV,PSPSP,PSPAUX)


      USE YOMMP    , ONLY : MYPROC   ,MYSETV   ,NPTRLL   ,MYLEVS   ,NPSP
      USE YOMDIM   , ONLY : NFLEVL   ,NFTHER   ,NFPASS   ,NSMAX    ,
     &            NUMP     ,LGPQ
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NCONF    ,NOPGMR   ,LMESSP
      USE YOMDYN   , ONLY : RDIVOR   ,RDIDIV   ,RDITG    ,RDIQ     ,
     &            RDISV    ,RDISP    ,RCORDIT  ,RDHU     ,TDT      ,
     &            FLCCRI   ,RFREIN   ,LFREIN
      USE YOMLAP   , ONLY : NASM0    ,NVALUE   ,MYMS     ,NSE0     ,
     &            RLAPDI   ,RLAPIN   ,RLGRIDFAC
      USE YOMNMIA  , ONLY : LNMIRQ
      USE YOMVAR   , ONLY : LJC
      USE YOMJG    , ONLY : LFGNMI
      USE YOMVX    , ONLY : VMAX
      USE YOMPPW   , ONLY : NFPP3E
      USE YOMNUD   , ONLY : NFNUDG   ,NTNUDG   ,LNUDG    ,LNUDDI   ,
     &            LNUDLP   ,LNUDSH   ,LNUDSV   ,LNUDTE   ,LNUDVO   ,
     &            XNUDDI   ,XNUDLP   ,XNUDSH   ,XNUDSV   ,XNUDTE   ,
     &            XNUDVO
      USE YOMSNU   , ONLY : XPNUDG   ,TNUDTE   ,TNUDSH   ,TNUDDI   ,
     &            TNUDVO   ,TNUDSV   ,TNUDLP

#ifdef DOC

!**** *SPCHOR* - HORIZONTAL SPECTRAL SPACE COMPUTATIONS

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SPCHOR(..)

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


!     Method.
!     -------
!        SPCHOR  works in the "normal" spectral domain where a
!                given processor owns NFLEVL levels and NSPEC2
!                spectral coefficients. NSPEC2 depends on MYSETW only,
!                and NFLEVL depends on MYSETV only

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original   : 87-11-24 (before 1997 spchor.F was part of spc.F)
!        R. EL Khatib 93-05-10: Spectral "brake"
!        D GIARD (Jan 1994): CDCONF='I'.
!        K. Yessad (Jan 1994): semi-implicit computations
!           with not reduced divergence + new formulation of variable
!           mesh horizontal diffusion + multitasking on m instead of n.
!        K. Yessad and R. El Khatib 94-02-18:
!                         Harmonisation of enhanced diffusions (LFREIN).
!        K. Yessad (April 1994): Unified horizontal diffusion scheme.
!        M. Hamrud 94-06-20: upper air grid-point file
!        M. Tolstykh 94-09-08: modified decentering in semi-Lag scheme
!        L. Isaksen 95-06-06: Reordering of spectral arrays
!        K. YESSAD (Nov 1995): removal of HDC horizontal diffusion scheme.
!        M. Hortal 96-04-25: CDCONF='F' for filtering spectral fields
!        L. Isaksen 96-05-05: NFLEV --> NFLEVG  for consistency only
!        M. Deque 96-07-03 : Nudging
!        M. Tolstykh 96-10-14: Fourier space horizontal diffusion
!        L. Isaksen 96-12-12: Merged with message passing version.
!                             Renamed and recoded. Based on J. Latour version


!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

      CHARACTER*1,INTENT(IN) ::  CDCONF
      INTEGER,INTENT(IN)    :: KM,KSTA,KEND
      REAL,INTENT(INOUT)    :: PSPVOR(:,:)
      REAL,INTENT(INOUT)    :: PSPDIV(:,:)
      REAL,INTENT(INOUT)    :: PSPT  (:,:)
      REAL,INTENT(INOUT)    :: PSPQ  (:,:)
      REAL,INTENT(INOUT)    :: PSPSV (:,:,:)
      REAL,INTENT(INOUT)    :: PSPSP (:)
      REAL,INTENT(INOUT)    :: PSPAUX(:,:,:)
! === END OF INTERFACE BLOCK ===

      REAL ZSPX(NFLEVL*(2+NFTHER+NFPASS)+1,0:NSMAX,2)
      REAL ZSPY(NFLEVL*(2+NFTHER+NFPASS)+1,0:NSMAX,2)

      REAL ZREF(KSTA:KEND)

!  ILEV0 is the ordinal of the first level for this processor
!  in the interval 1:NFLEVG

      ILEV0=NPTRLL(MYSETV) - 1

!  The use of NVALUE must match the definition in sulap.F
!  NVALUE is the value of N for the index given (1:NSPEC2)

! ---------------------------------------------------------------

      IF (NCONF.EQ.1.OR.NCONF.EQ.101.OR.(NCONF.EQ.151.AND.LNMIRQ)
     &   .OR.(NCONF.EQ.151.AND.LJC).OR.(NCONF/100.EQ.1.AND.LFGNMI)
     &   .OR.NCONF.EQ.131.OR.NCONF.EQ.301.OR.NCONF.EQ.401
     &   .OR.NCONF.EQ.501.OR.NCONF.EQ.601.OR.NCONF.EQ.801)THEN

        IF (CDCONF.EQ.'A'.OR.CDCONF.EQ.'I') THEN


!*        1.    SPECIAL ENHANCED HORIZONTAL DIFFUSION.
!              --------------------------------------

          IF (LFREIN) THEN

            DO JLEV=1,NFLEVL
              ILEVG=ILEV0+JLEV
!OCL NOVREC
              DO JSP=KSTA,KEND
                ZCFL=ABS(TDT*0.5)*SQRT(ABS(RLAPDI(NVALUE(JSP))))*
     &             VMAX(JLEV+ILEV0)
                ZFACFR= 1./(1.+RFREIN*MAX(0.,ZCFL-FLCCRI))
                PSPVOR(JLEV,JSP)=PSPVOR(JLEV,JSP)*ZFACFR
                PSPDIV(JLEV,JSP)=PSPDIV(JLEV,JSP)*ZFACFR
                PSPT  (JLEV,JSP)=(PSPT (JLEV,JSP)+RCORDIT(ILEVG)*
     &             PSPSP(JSP)*RFREIN*MAX(0.,ZCFL-FLCCRI))*ZFACFR
                IF(.NOT.LGPQ) THEN
                  PSPQ(JLEV,JSP)=PSPQ(JLEV,JSP)*ZFACFR
                ENDIF
              ENDDO
            ENDDO

            DO JVAR=1,NFPASS
              DO JLEV=1,NFLEVL
!OCL NOVREC
                DO JSP=KSTA,KEND
                  IN=NVALUE(JSP)
                  ZCFL=ABS(TDT*0.5)*SQRT(ABS(RLAPDI(IN)))*
     &                 VMAX(JLEV+ILEV0)
                  ZFACFR= 1./(1.+RFREIN*MAX(0.,ZCFL-FLCCRI))
                  PSPSV(JLEV,JSP,JVAR)=PSPSV(JLEV,JSP,JVAR)*ZFACFR
                ENDDO
              ENDDO
            ENDDO

          ENDIF


!     ------------------------------------------------------------------

!*        2.    HORIZONTAL DIFFUSION ON WORK SPHERE.
!              ------------------------------------

          IF (CDCONF.EQ.'A') THEN

            IF (NOPGMR.EQ.0.OR.NOPGMR.EQ.4) THEN

!           3.1  Horizontal diffusion on work sphere.


              ZDT=ABS(TDT)
              DO JLEV=1,NFLEVL
                ILEVG=ILEV0+JLEV
!OCL NOVREC
                DO JSP=KSTA,KEND
                  IN=NVALUE(JSP)
                  PSPVOR(JLEV,JSP)=PSPVOR(JLEV,JSP)
     &            /(1.+ZDT*RDIVOR(JLEV,IN))
                  PSPDIV(JLEV,JSP)=PSPDIV(JLEV,JSP)
     &            /(1.+ZDT*RDIDIV(JLEV,IN))
                  PSPT  (JLEV,JSP)=(PSPT  (JLEV,JSP)
     &            +RCORDIT(ILEVG)*PSPSP(JSP)*ZDT*RDITG(ILEVG,IN))
     &            /(1.+ZDT*RDITG(ILEVG,IN))
                  IF(.NOT.LGPQ) THEN
                    PSPQ(JLEV,JSP)=PSPQ(JLEV,JSP)
     &              /(1.+ZDT*RDIQ(JLEV,IN))
                  ENDIF
                ENDDO
              ENDDO

!OCL NOVREC
              DO JSP=KSTA,KEND
                PSPSP(JSP)=PSPSP(JSP)/(1.+ZDT*RDISP(NVALUE(JSP)))
              ENDDO

              DO JVAR=1,NFPASS
                DO JLEV=1,NFLEVL
!OCL NOVREC
                  DO JSP=KSTA,KEND
                    PSPSV (JLEV,JSP,JVAR)=PSPSV (JLEV,JSP,JVAR)
     &               /(1.+ZDT*RDISV(JLEV,NVALUE(JSP)))
                  ENDDO
                ENDDO
              ENDDO

            ELSEIF (NOPGMR.EQ.2) THEN

!             4.2  Unified horizontal diffusion scheme.

              ZSPX(:,:,:)=0.0
              ZSPY(:,:,:)=0.0

! Trick to be able to use the same code with and without Message Passing
! If LMESSP all waves are treated in this call to spchor.F 
! If LMESSP=.F. only KM is treated, to allow for Macro-tasking over M

              IF (LMESSP) THEN
                INUMPCAL=NUMP
              ELSE
                INUMPCAL=1
              ENDIF

              DO JMLOC=1,INUMPCAL

                IF (LMESSP) THEN
                  IM=MYMS(JMLOC)
                ELSE
                  IM=KM
                ENDIF

                DO JN=IM,NSMAX
                  JSE=NASM0(IM)+2*(JN-IM)
                  ZLAPIN=RLAPIN(JN)
                  DO JLEV=1,NFLEVL
                    ILEVG=ILEV0+JLEV
                    ZSPX(JLEV         ,JN,1)=PSPVOR(JLEV,JSE  )*ZLAPIN
                    ZSPX(JLEV         ,JN,2)=PSPVOR(JLEV,JSE+1)*ZLAPIN
                    ZSPX(JLEV+  NFLEVL,JN,1)=PSPDIV(JLEV,JSE  )*ZLAPIN
                    ZSPX(JLEV+  NFLEVL,JN,2)=PSPDIV(JLEV,JSE+1)*ZLAPIN
                    ZSPX(JLEV+2*NFLEVL,JN,1)=PSPT(JLEV,JSE  )
     &                  -RCORDIT(ILEVG)*PSPSP(JSE  )
                    ZSPX(JLEV+2*NFLEVL,JN,2)=PSPT(JLEV,JSE+1)
     &                  -RCORDIT(ILEVG)*PSPSP(JSE+1)
                    IF (.NOT.LGPQ) THEN
                      ZSPX(JLEV+3*NFLEVL,JN,1)=PSPQ(JLEV,JSE  )
                      ZSPX(JLEV+3*NFLEVL,JN,2)=PSPQ(JLEV,JSE+1)
                    ENDIF
                  ENDDO
                ENDDO

                DO JVAR=1,NFPASS
                  IL=NFLEVL*(2+NFTHER+JVAR-1)
                  DO JLEV=1,NFLEVL
                    DO JN=IM,NSMAX
                      JSE=NASM0(IM)+2*(JN-IM)
                      ZSPX(JLEV+IL,JN,1)=PSPSV (JLEV,JSE  ,JVAR)
                      ZSPX(JLEV+IL,JN,2)=PSPSV (JLEV,JSE+1,JVAR)
                    ENDDO
                  ENDDO
                ENDDO

                ILL=NFLEVL*(2+NFTHER+NFPASS)+1
                DO JN=IM,NSMAX
                  JSE=NASM0(IM)+2*(JN-IM)
                  ZSPX(ILL,JN,1)=PSPSP(JSE  )
                  ZSPX(ILL,JN,2)=PSPSP(JSE+1)
                ENDDO


                IS0=NSE0(IM)
                CALL MXTURHD(NSMAX+1-IM,ILL,ILL,2,.TRUE.,
     &                 RDHU(1,IS0+1,1),RDHU(1,IS0+1,2),RDHU(1,IS0+1,3),
     &                 ZSPX(1,IM,1),ZSPY(1,IM,1))
                CALL MXTURHD(NSMAX+1-IM,ILL,ILL,3,.FALSE.,
     &                 RDHU(1,IS0+1,1),RDHU(1,IS0+1,4),RDHU(1,IS0+1,5),
     &                 ZSPX(1,IM,1),ZSPY(1,IM,1))


                IF (IM.GT.0) THEN
                  CALL MXTURHD(NSMAX+1-IM,ILL,ILL,2,.TRUE.,
     &                  RDHU(1,IS0+1,1),RDHU(1,IS0+1,2),RDHU(1,IS0+1,3),
     &                  ZSPX(1,IM,2),ZSPY(1,IM,2))
                  CALL MXTURHD(NSMAX+1-IM,ILL,ILL,3,.FALSE.,
     &                  RDHU(1,IS0+1,1),RDHU(1,IS0+1,4),RDHU(1,IS0+1,5),
     &                  ZSPX(1,IM,2),ZSPY(1,IM,2))
                ENDIF

                DO JN=IM,NSMAX
                  JSE=NASM0(IM)+2*(JN-IM)
                  ZLAPDI=RLAPDI(JN)
                  DO JLEV=1,NFLEVL
                    ILEVG=ILEV0+JLEV
                    PSPVOR(JLEV,JSE  )=ZSPY(JLEV       ,JN,1)*ZLAPDI
                    PSPVOR(JLEV,JSE+1)=ZSPY(JLEV       ,JN,2)*ZLAPDI
                    PSPDIV(JLEV,JSE  )=ZSPY(JLEV+NFLEVL,JN,1)*ZLAPDI
                    PSPDIV(JLEV,JSE+1)=ZSPY(JLEV+NFLEVL,JN,2)*ZLAPDI
                    PSPT(JLEV,JSE  )=ZSPY(JLEV+2*NFLEVL,JN,1)
     &                +RCORDIT(ILEVG)*ZSPY(ILL,JN,1)
                    PSPT(JLEV,JSE+1)=ZSPY(JLEV+2*NFLEVL,JN,2)
     &                +RCORDIT(ILEVG)*ZSPY(ILL,JN,2)
                    IF (.NOT.LGPQ) THEN
                      PSPQ(JLEV,JSE  )=ZSPY(JLEV+3*NFLEVL,JN,1)
                      PSPQ(JLEV,JSE+1)=ZSPY(JLEV+3*NFLEVL,JN,2)
                    ENDIF
                  ENDDO
                ENDDO

                DO JVAR=1,NFPASS
                  IL=NFLEVL*(2+NFTHER+JVAR-1)
                  DO JN=IM,NSMAX
                    JSE=NASM0(IM)+2*(JN-IM)
                    DO JLEV=1,NFLEVL
                      PSPSV (JLEV,JSE  ,JVAR)=ZSPY(JLEV+IL,JN,1)
                      PSPSV (JLEV,JSE+1,JVAR)=ZSPY(JLEV+IL,JN,2)
                    ENDDO
                  ENDDO
                ENDDO

                DO JN=IM,NSMAX
                  JSE=NASM0(IM)+2*(JN-IM)
                  PSPSP(JSE  )=ZSPY(ILL,JN,1)
                  PSPSP(JSE+1)=ZSPY(ILL,JN,2)
                ENDDO

              ENDDO

            ENDIF

          ENDIF


!     ------------------------------------------------------------------

!*       3     NUDGING.
!              --------

          IF (CDCONF.EQ.'A'.AND.LNUDG) THEN

!           TEMPERATURE

            IF(LNUDTE)THEN
              ZUSNUD=1./(1.+XNUDTE)
              DO JLEV=1,NFLEVL
                ILEV=MYLEVS(JLEV)
                IF (ILEV.GE.NTNUDG) THEN
                  ZREF(:)=0.
                  DO JSTEP=1,NFNUDG 
                    DO JSP=KSTA,KEND
                      ZREF(JSP)=ZREF(JSP)+
     &                         TNUDTE(JSP,JLEV,JSTEP)*XPNUDG(JSTEP)
                    ENDDO
                  ENDDO

                  DO JSP=KSTA,KEND
                    PSPT(JLEV,JSP)=(PSPT(JLEV,JSP)
     &                  +XNUDTE*ZREF(JSP))*ZUSNUD
                  ENDDO
                ENDIF
              ENDDO
            ENDIF

!           SPECIFIC HUMIDITY

            IF(LNUDSH)THEN
              ZUSNUD=1./(1.+XNUDSH)
              DO JLEV=1,NFLEVL
                ILEV=MYLEVS(JLEV)
                IF (ILEV.GE.NTNUDG) THEN
                  ZREF(:)=0.
                  DO JSTEP=1,NFNUDG
                    DO JSP=KSTA,KEND
                      ZREF(JSP)=ZREF(JSP)+
     &                         TNUDSH(JSP,JLEV,JSTEP)*XPNUDG(JSTEP)
                    ENDDO
                  ENDDO

                  DO JSP=KSTA,KEND
                    PSPQ(JLEV,JSP)=(PSPQ(JLEV,JSP)
     &                   +XNUDSH*ZREF(JSP))*ZUSNUD
                  ENDDO
                ENDIF
              ENDDO
            ENDIF

!                              VORTICITY

            IF(LNUDVO)THEN
              ZUSNUD=1./(1.+XNUDVO)
              DO JLEV=1,NFLEVL
                ILEV=MYLEVS(JLEV)
                IF (ILEV.GE.NTNUDG) THEN
                  ZREF(:)=0.
                  DO JSTEP=1,NFNUDG
                    DO JSP=KSTA,KEND
                      ZREF(JSP)=ZREF(JSP)+
     &                     TNUDVO(JSP,JLEV,JSTEP)*XPNUDG(JSTEP)
                    ENDDO
                  ENDDO

                  DO JSP=KSTA,KEND
                    PSPVOR(JLEV,JSP)=(PSPVOR(JLEV,JSP)
     &                   +XNUDVO*ZREF(JSP))*ZUSNUD
                  ENDDO
                ENDIF
              ENDDO
            ENDIF

!                              DIVERGENCE

            IF(LNUDDI)THEN
              ZUSNUD=1./(1.+XNUDDI)
              DO JLEV=1,NFLEVL
                ILEV=MYLEVS(JLEV)
                IF (ILEV.GE.NTNUDG) THEN
                  ZREF(:)=0.
                  DO JSTEP=1,NFNUDG
                    DO JSP=KSTA,KEND
                      ZREF(JSP)=ZREF(JSP)+
     &                       TNUDDI(JSP,JLEV,JSTEP)*XPNUDG(JSTEP)
                    ENDDO
                  ENDDO

                  DO JSP=KSTA,KEND
                    PSPDIV(JLEV,JSP)=(PSPDIV(JLEV,JSP)
     &               +XNUDDI*ZREF(JSP))*ZUSNUD
                  ENDDO
                ENDIF
              ENDDO
            ENDIF

!                              SCALAR VARIABLES

            IF(LNUDSV)THEN
              ZUSNUD=1./(1.+XNUDSV)
              DO JLEV=1,NFLEVL
                ILEV=MYLEVS(JLEV)
                IF (ILEV.GE.NTNUDG) THEN
                  DO JVAR=1,NFPASS
                    ZREF(:)=0.
                    DO JSTEP=1,NFNUDG
                      DO JSP=KSTA,KEND
                        ZREF(JSP)=ZREF(JSP)+
     &                        TNUDSV(JSP,JLEV,JVAR,JSTEP)*XPNUDG(JSTEP)
                      ENDDO
                    ENDDO

                    DO JSP=KSTA,KEND
                      PSPSV(JLEV,JSP,JVAR)=(PSPSV(JLEV,JSP,JVAR)
     &                 +XNUDSV*ZREF(JSP))*ZUSNUD
                    ENDDO
                  ENDDO
                ENDIF
              ENDDO
            ENDIF

!                              SURFACE PRESSURE

            IF(LNUDLP.AND.NPSP.EQ.1)THEN
              ZUSNUD=1./(1.+XNUDLP)
              ZREF(:)=0.
              DO JSTEP=1,NFNUDG
                DO JSP=KSTA,KEND
                  ZREF(JSP)=ZREF(JSP)+TNUDLP(JSP,JSTEP)*XPNUDG(JSTEP)
                ENDDO
              ENDDO
              DO JSP=KSTA,KEND
                PSPSP(JSP)=(PSPSP(JSP)+XNUDLP*ZREF(JSP))*ZUSNUD
              ENDDO
            ENDIF

          ENDIF

        ENDIF

!     ------------------------------------------------------------------

!*        4.   SMOOTHING OF AUX FIELDS FOR LINEAR GRID CASE.
!              --------------------------------------------

        IF (CDCONF.EQ.'F') THEN
          IF (KM.LE.0.AND.MYPROC.EQ.1) WRITE(NULOUT,*) 
     &      ' FIELDS IN PRESS. FILTERED'
          DO JV=1,NFPP3E
            DO JLEV=1,NFLEVL
!OCL NOVREC
              DO JSP=KSTA,KEND
                ZFACT=RLGRIDFAC(NVALUE(JSP))
                PSPAUX(JLEV,JSP,JV)=PSPAUX(JLEV,JSP,JV)*ZFACT
              ENDDO
            ENDDO
          ENDDO     
        ENDIF

      ENDIF

      RETURN

      END SUBROUTINE SPCHOR
