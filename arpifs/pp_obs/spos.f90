      SUBROUTINE SPOS(KM,KSTA,KEND)


      USE YOMCT0   , ONLY : LMESSP
      USE YOMAFN   , ONLY : CNAM3DS  ,CNAM2DS  ,CNZ      ,CNT      ,
     &            CNR      ,CNMSL
      USE YOMDIM   , ONLY : NSMAX    ,NPMAX    ,NCMAX    ,NUMP
      USE YOMLAP   , ONLY : NASM0    ,NVALUE   ,MYMS
      USE YOMFPSP  , ONLY : SPAFP    ,SPBFP    ,SPDFP
      USE YOMFPC   , ONLY : CFPFMT   ,NFPDOM
      USE YOMFP4   , ONLY : NSPAFP   ,NSPBFP   ,NSPDFP   ,NGT0FPB  ,
     &            NGT03FP
      USE PTRFP4   , ONLY : NFLDAFP
      USE YOMFPF   , ONLY : NFMAX    ,RFPFIL   ,RFPMAT   ,NFPWID   ,
     &            RFPEPS   ,RFPBEL   ,RFPBEG   ,RFPBET   ,RFPBEP   ,
     &            RFPBEH   ,LFPFIL   ,LFPBEL   ,LFPBEG   ,LFPBET   ,
     &            LFPBEP   ,LFPBEH

#ifdef DOC

!**** *SPOS*  - SPECTRAL POST-PROCESSING - FULL POS

!     PURPOSE.
!     --------
!        To modify the post-processed fields in the spectral space :
!        -Overtruncation of each field if required
!        -Horizontal filter for each derivative

!**   INTERFACE.
!     ----------
!       *CALL* *SPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!          INPUT:
!           KM       : zonal wave number
!                      used only if LMESSP=.F.; LFPFIL=.T.; NSMAX < NCMAX
!           KSTA     : first spectral coefficient processed
!           KEND     : last spectral coefficient processed

!        IMPLICIT ARGUMENTS
!        --------------------
!          See #include below.

!     METHOD.
!     -------
!        See documentation about FULL-POS.

!     EXTERNALS.
!     ----------
!        Calls MXMAOP.
!        Is called by SPCM.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!        Modified : 97-06-09 K. YESSAD  - A-parallelisation, F90 rewriting.
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     DUMMY:
      INTEGER,INTENT(IN) :: KM,KSTA,KEND

!     LOCAL:
!     II    : =1 if KM=0 ; =2 if not
!     ZSPD  : ALL input derivatives for the working wavenumber
!     ZSPD  : ALL output derivatives of ONE subdomain for the working wavenumber
!     ZSPB  : output derivatives for ONE field for the working wavenumber
!     IDIM  : first dimension of ZSPD, ZSPB
!     ISM   : start adress of matrix in RFPMAT

      REAL,ALLOCATABLE :: ZSPD(:,:,:)
      REAL,ALLOCATABLE :: ZSPB(:,:,:)
      REAL ZPFIL(0:NSMAX)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS FOR ALL ZONAL WAVE NUMBERS.
!              -------------------------------------------------------

      IF (LMESSP) THEN
        INUMPCAL=NUMP
      ELSE
        INUMPCAL=1
      ENDIF

!     ------------------------------------------------------------------

!*       2.    FILTERING OF DERIVATIVES.
!              -------------------------

      IF (NSPDFP.GT.0.AND.CFPFMT.NE.'MODEL') THEN

        IF (LFPFIL) THEN

!*       2.1   FILTER.

          IF (NSMAX.LT.NCMAX) THEN

!*            2.1.1   CASE NSMAX < NCMAX.

            DO JMLOC=1,INUMPCAL

              IF (LMESSP) THEN
                IM=MYMS(JMLOC)
              ELSE
                IM=KM
              ENDIF

!*            2.1.1.1 INPUT MEMORY TRANSFER

              II=1+MIN(1,IABS(IM))
              ISM= (NSMAX+1)*(NSMAX+2)*(2*NSMAX+3)/6
     &            -(NSMAX+1-IM)*(NSMAX+2-IM)*(2*NSMAX+3-2*IM)/6
              IDIM=2*((NSMAX+1-IM)/2)+1
              ALLOCATE(ZSPD(IDIM,NSPDFP,2))
              ALLOCATE(ZSPB(IDIM,NSPDFP,2))

              DO JFLD=1,NSPDFP
                DO JN=IM,NSMAX
                  ISE=NASM0(IM)+2*(JN-IM)
                  ZSPD(JN+1-IM,JFLD,1)=SPDFP(JFLD,ISE  )
                  ZSPD(JN+1-IM,JFLD,2)=SPDFP(JFLD,ISE+1)
                ENDDO
              ENDDO

!*             2.1.1.2 HORIZONTAL FILTER THEN OUTPUT MEMORY TRANSFER

              DO JDOM=1,NFPDOM
                IF (NFMAX(JDOM).LT.NCMAX) THEN
                  CALL MXMAOP(RFPMAT(ISM+1,JDOM),1,NSMAX+1-IM,
     &                        ZSPD,1,IDIM,ZSPB,1,IDIM,
     &                        NSMAX+1-IM,NSMAX+1-IM,II*NSPDFP)
                  DO JFLD=1,NSPDFP
                    DO JN=IM,NSMAX
                      ISE=NASM0(IM)+2*(JN-IM)
                      SPBFP((JFLD-1)*NFPDOM+JDOM,ISE  )=
     &                             ZSPB(JN+1-IM,JFLD,1)
                      SPBFP((JFLD-1)*NFPDOM+JDOM,ISE+1)=
     &                             ZSPB(JN+1-IM,JFLD,2)
                    ENDDO
                  ENDDO
                ELSE
                  DO JF=1,NSPDFP
                    DO JN=IM,NSMAX
                      ISE=NASM0(IM)+2*(JN-IM)
                      SPBFP((JF-1)*NFPDOM+JDOM,ISE  )=SPDFP(JF,ISE  )
                      SPBFP((JF-1)*NFPDOM+JDOM,ISE+1)=SPDFP(JF,ISE+1)
                    ENDDO
                  ENDDO
                ENDIF
              ENDDO

              DEALLOCATE(ZSPD)
              DEALLOCATE(ZSPB)

            ENDDO

          ELSE

!*            2.1.2   CASE NSMAX = NCMAX.

            DO JDOM=1,NFPDOM
              IF (NFMAX(JDOM).LT.NSMAX) THEN
                DO JF=1,NSPDFP
                  DO JSE=KSTA,KEND
                    IN=NVALUE(JSE)
                    SPBFP((JF-1)*NFPDOM+JDOM,JSE  )=
     &                 SPDFP(JF,JSE  )*RFPFIL(IN,JDOM)
                  ENDDO
                ENDDO
              ELSE
                DO JF=1,NSPDFP
                  DO JSE=KSTA,KEND
                    SPBFP((JF-1)*NFPDOM+JDOM,JSE  )=SPDFP(JF,JSE  )
                  ENDDO
                ENDDO
              ENDIF
            ENDDO

          ENDIF

        ELSE

!*       2.2   NO FILTER.

          DO JDOM=1,NFPDOM
            DO JF=1,NSPDFP
              DO JSE=KSTA,KEND
                SPBFP((JF-1)*NFPDOM+JDOM,JSE  )=SPDFP(JF,JSE  )
              ENDDO
            ENDDO
          ENDDO

        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*       3.    BELL-SHAPED FILTER.
!              -------------------

      DO JFLD=1,NSPAFP
        IF (JFLD.LE.NSPAFP-(NGT0FPB-NGT03FP)) THEN
          IF (CNAM3DS(NFLDAFP(JFLD)).EQ.CNZ) THEN  
            LLBEL=LFPBEG
            IF (LFPBEG) ZB=-0.5*RFPBEG/REAL(NSMAX**2)
          ELSEIF (CNAM3DS(NFLDAFP(JFLD)).EQ.CNT) THEN
            LLBEL=LFPBET
            IF (LFPBET) ZB=-0.5*RFPBET/REAL(NSMAX**2)
          ELSEIF (CNAM3DS(NFLDAFP(JFLD)).EQ.CNR) THEN
            LLBEL=LFPBEH
            IF (LFPBEH) ZB=-0.5*RFPBEH/REAL(NSMAX**2)
          ELSE
            LLBEL=LFPBEL
            IF (LFPBEL) ZB=-0.5*RFPBEL/REAL(NSMAX**2)
          ENDIF
        ELSE
          IF (CNAM2DS(NFLDAFP(JFLD)).EQ.CNMSL) THEN
            LLBEL=LFPBEP
            IF (LFPBEP) ZB=-0.5*RFPBEP/REAL(NSMAX**2)
          ELSE
            LLBEL=LFPBEL
            IF (LFPBEL) ZB=-0.5*RFPBEL/REAL(NSMAX**2)
          ENDIF
        ENDIF
        IF (LLBEL) THEN
          DO JSE=KSTA,KEND
            IN=NVALUE(JSE)
            SPAFP(JFLD,JSE  )=SPAFP(JFLD,JSE  )
     &                       *EXP(ZB*REAL(IN)*REAL(IN))
          ENDDO
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

!*       4.    SMOOTHED OVERTRUNCATION OF EACH FIELD.
!              --------------------------------------

      IF (NPMAX.LT.NSMAX) THEN

        IF (NSPAFP.GT.0) THEN
          ZK=LOG((1.-RFPEPS)/RFPEPS)/REAL(NFPWID)
          DO JN=0,NSMAX
            ZPFIL(JN)=0.5*(1.-TANH(ZK*REAL(JN-NPMAX)))
          ENDDO
          DO JFLD=1,NSPAFP
            DO JSE=KSTA,KEND
              IN=NVALUE(JSE)
              SPAFP(JFLD,JSE  )=SPAFP(JFLD,JSE  )*ZPFIL(IN)
            ENDDO
          ENDDO
        ENDIF

        IF (NSPDFP.GT.0) THEN
          ZK=LOG((1.-RFPEPS)/RFPEPS)/REAL(NFPWID)
          DO JN=0,NPMAX
            ZPFIL(JN)=1.
          ENDDO
          DO JN=NPMAX+1,NSMAX
            ZPFIL(JN)=0.5*(1.-TANH(ZK*REAL(JN-NPMAX)))
          ENDDO
          IF (CFPFMT.EQ.'MODEL') THEN
            DO JFLD=1,NSPBFP
              DO JSE=KSTA,KEND
                IN=NVALUE(JSE)
                SPDFP(JFLD,JSE  )=SPDFP(JFLD,JSE  )*ZPFIL(IN)
              ENDDO
            ENDDO
          ELSE
            DO JFLD=1,NSPBFP
              DO JSE=KSTA,KEND
                IN=NVALUE(JSE)
                SPBFP(JFLD,JSE  )=SPBFP(JFLD,JSE  )*ZPFIL(IN)
              ENDDO
            ENDDO
          ENDIF
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SPOS
