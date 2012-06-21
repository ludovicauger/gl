      SUBROUTINE INCLIB


      USE YOMCLI   , ONLY : NPINT    ,NDATX    ,NDATY
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEV    ,NSMAX    ,NSEFRE   ,NSPEC2   ,LOZSP
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NQUAD
      USE YOMLEG   , ONLY : RMU
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,VALH     ,VBH      ,
     &            NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,RSTRET   ,
     &            VP00     ,NSTAGP
      USE YOMLAP   , ONLY : NSPINDX
      USE YOMSTA   , ONLY : STPRE
      USE YOMCST   , ONLY : RNAVO    ,RMD      ,RMO3
      USE PTRSPOR  , ONLY : XRNM     ,XREV

#ifdef DOC
!**** *INCLIB*

!     PURPOSE.
!     --------

!      Interpolation of the fields used in the linear photochemical
!      parameterization od ozone

!**   INTERFACE.
!     ----------

!     CALL INCLIB

!     METHOD.
!     -------

!      The fields are read on units 11,12,...,22 (one unit per month).
!      They are interpolated on the gaussian grid.
!      Then they are interpolated linearly in pressure
!      Finally they are written on Arpege file units 41,42,...,52

!     EXTERNALS.
!     ----------

!     FAITOU
!     CHIEN
!     INTER8
!     INTRV2
!     FAIENC
!     LFILAF
!     FAIRME

!     AUTHORS.
!     --------

!         M. DEQUE  JAN 91 .

!     MODIFICATIONS.
!     --------------

!        modified by M. Deque 91-06-01 (mixing ratio in mass instead of volume)
!        Modified by R. EL Khatib : 94-03-08 comdeck YOMCLB
!        modified by M. Deque 95-10-30 (new input fields)
!        modified by M. Deque 96-05-02 (new input fields)
!        modified by M. Deque 98-02-09 (close fields)
!        modified by D. Giard 98-09-17 (option for spectral fields)
!        Modified 98-08-10 by K. YESSAD: partial removal of LRPOLE option.
!         - LRPOLE has been removed from YOMCT0 and 'CALL CHIEN' 
!           (assumed to be F).
!         - Call to POLADD and write poles on FA files is still made.
!        modified by D. Giard 98-12-08 (YOMCLI instead of PARAMETER)

#endif
      IMPLICIT LOGICAL(L)

!*    Source grid description
!       NDATY/IPLAT : Number of latitudes (must be even)
!       NDATX/IPLON : Number of longitudes
!       JPNIV/IPNIV : Number of pressure levels
!       JPNCH/IPNCH : Number of fields
!*    Successive versions :
!                NDATY=31,NDATX=2,JPNIV=32,JPNCH=7
!                NDATY=36,NDATX=2,JPNIV=40,JPNCH=7
!                NDATY=64,NDATX=2,JPNIV=26,JPNCH=7

      PARAMETER(JPNIV=26,JPNCH=7,JPBX=2,JPBY=2,JPNMOI=12,JPLEV=100)

      REAL,ALLOCATABLE :: ZFLD (:,:,:),ZPD(:,:,:),ZAUX(:,:)
      REAL ZC(NDGL*NDLON,JPNIV),ZP(NDGL*NDLON,JPNIV)
     &    ,ZS(NDGL*NDLON,NFLEV)
      REAL ZBO(NDGL+1),ZLONG(NDGL),ZMU(NDGL*NDLON),ZSLA(NDGL*NPINT)
     &    ,ZSLO(NDLON*NPINT,NDGL),ZCLO(NDLON*NPINT,NDGL)
      REAL ZRNM(NSPEC2),ZSCALE(JPNCH)

      CHARACTER CLSUFF(JPNCH)*20,CLNOMC*16,CLNOMF*14,CLCOM*2

!     ------------------------------------------------------------------
!*
!     1. SET INITIAL VALUES.
!        -------------------

      IF (NFLEV.GT.JPLEV) CALL ABOR1(' INCLIB : NFLEV TOO HIGH !')
      ZEPS=1.E-6

!     Grids.

      ICO=NPINT*NPINT
      INJQ=NDGL*NPINT
      INIQ=NDLON*NPINT
      ILENT=NDGL*NDLON
      IDATX=NDATX+2*JPBX
      IDATY=NDATY+2*JPBY
      ILEND=NDATX*NDATY

      ILENE=0
      CALL GEO923(NPINT,ILENE,ZBO,ZLONG,ZMU,ZSLA,ZSLO,ZCLO)

!     Arpege fields identifiers and scaling.

      DO JC=1,JPNCH
        WRITE(UNIT=CLSUFF(JC),FMT='(''OZONE.A'',I1)') JC
        ZSCALE(JC)=1.
        IF (JC.EQ.1.OR.JC.EQ.2.OR.JC.EQ.5) ZSCALE(JC)=RMO3/RMD
        IF (JC.EQ.6)                       ZSCALE(JC)=RMO3*10./RNAVO
        IF (JC.EQ.7)                       ZSCALE(JC)=.1*RNAVO/RMD
      ENDDO

      LLCOSP=LOZSP

!     ARPEGE files.

      INUM=3
      IREP=0
      IARI=0
      IARP=NFLEV*JPNCH
      CLNOMC='Const.Clim.Surfa'
      LLIMST=.TRUE.
      IMES=1

!     Loop on the months.

      DO JMOIS=1,JPNMOI

!     ------------------------------------------------------------------
!*
!     2. OPEN FILES.
!        -----------

!     Open Arpege file.
        WRITE (UNIT=CLNOMF,FMT='(''Const.Clim.'',I2.2)') JMOIS
        CALL FAITOU(IREP,INUM,.TRUE.,CLNOMF,'OLD',.TRUE.,LLIMST,
     &              IMES,IARP,IARI,CLNOMC)

!     Check geometry.
        IINF=0
        LLPOLE=.TRUE. 
        CALL CHIEN(CLNOMC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,
     &             NDGL,NDLON,NLOEN,NMEN,RMU,NHTYP,NFLEV,VP00,VALH,VBH,
     &             NQUAD,IINF,NDGSA,NDGEN,ZEPS,LLPOLE,NULOUT)
        IF (LLPOLE) CALL ABOR1(' CLIM. FILES MUST NOT HAVE POLES !')

!     Open and check Source file.

        INSOUR=10+JMOIS
        ILCOM=0
        CLCOM=' '
        OPEN(INSOUR,FORM='UNFORMATTED')
        READ(INSOUR) IPNCH
        WRITE(NULOUT,FMT='('' IPNCH '',I3)') IPNCH
        IF (IPNCH.GT.JPNCH) CALL ABOR1('INCLIB: TOO MANY FIELDS !')

!     Loop and the fields.

        DO JCH=1,IPNCH

!     ------------------------------------------------------------------
!*
!     3. READ FIELDS.
!        ------------

!     Read field characteristics.
          READ(INSOUR) ICH,IPNIV,IPLAT,IPLON

          WRITE(NULOUT,FMT=
     &      '('' ICH'',I3,'' IPNIV'',I3,'' IPLAT'',I4,'' IPLON'',I4)')
     &      ICH,IPNIV,IPLAT,IPLON

          IF (IPNIV.NE.JPNIV.OR.IPLAT.NE.NDATY.OR.IPLON.NE.NDATX) THEN
            WRITE(NULOUT,FMT=
     &        '('' ICH'',I3,'' JPNIV'',I3,'' NDATY'',I4,'' NDATX'',I4)')
     &        ICH,JPNIV,NDATY,NDATX
            CALL ABOR1('INCLIB: BAD SIZE OF INPUT FIELDS !')
          ENDIF

!     Read pressure levels (the same for all fields and months).
          ALLOCATE ( ZAUX (NDATY,JPNIV))
          READ (INSOUR) ZAUX

          IF (JCH.EQ.1.AND.JMOIS.EQ.1) THEN

            WRITE(NULOUT,FMT='('' PRESSURE LEVELS'')')
            WRITE(NULOUT,FMT='(10F8.0)') (ZAUX(1,JL),JL=1,JPNIV)

            ALLOCATE (  ZPD (IDATX,IDATY,JPNIV) )

            DO JL=1,JPNIV
              DO JJ=1+JPBY,NDATY+JPBY
                DO JI=1+JPBX,NDATX+JPBX
                  IZ=JJ-JPBY
                  ZPD(JI,JJ,JL)=ZAUX(IZ,JL)
               ENDDO
              ENDDO
            ENDDO

          ENDIF

          DEALLOCATE ( ZAUX )

!     Read field at each pressure level.
          ALLOCATE ( ZFLD (IDATX,IDATY,JPNIV) )
          ALLOCATE ( ZAUX (ILEND,1))

          DO JL=1,JPNIV

            READ (INSOUR) ZAUX

            DO JI=1+JPBX,NDATX+JPBX
              DO JJ=1+JPBY,NDATY+JPBY
                IZ=(JI-JPBX)+(JJ-1-JPBY)*NDATX
                ZFLD(JI,JJ,JL)=ZAUX(IZ,1)*ZSCALE(JCH)
              ENDDO
            ENDDO

          ENDDO

          DEALLOCATE ( ZAUX )

!     ------------------------------------------------------------------
!*
!     4. INTERPOLATIONS.
!        ---------------

!     Interpolation of pressure levels (only once).
          IF (JCH.EQ.1.AND.JMOIS.EQ.1) THEN
            CALL INTER8(NDGL,NDLON,IDATY,IDATX,IPNIV,NPINT,ILENE,
     &                  ICO,INJQ,INIQ,NLOEN(1),ILENT,ZP,ZPD,
     &                  ZSLA,ZSLO,ZCLO)
          ENDIF

!     Horizontal interpolation (4 points).

          CALL INTER8(NDGL,NDLON,IDATY,IDATX,IPNIV,NPINT,ILENE,
     &                ICO,INJQ,INIQ,NLOEN(1),ILENT,ZC,ZFLD,
     &                ZSLA,ZSLO,ZCLO)

!     Vertical interpolation (linear in pressure).

          CALL INTRV2(ZC,ZS,ILENE,IPNIV,NFLEV,ZP,STPRE,ILENT,ILENT)

!     ------------------------------------------------------------------
!*
!     5. WRITE FIELDS.
!        -------------

          IF (LOZSP) THEN

!     Spectral transform if required.
            DO JL=1,NFLEV
              INDIK=0
              DO JJ=1,NDGL
                DO JI=1,NLOEN(JJ)
                  INDIC=INDIK+JI
                  XREV(JI+NSTAGP(JJ))=ZS(INDIC,JL)
                ENDDO
                INDIK=INDIK+NLOEN(JJ)
              ENDDO
              CALL REESPESM(1,1,ZRNM,XREV)
              DO JSP=1,NSEFRE
                XRNM(JSP)=ZRNM(NSPINDX(JSP))
              ENDDO

!     Write on Arpege file.
              CALL FAIENC(IREP,INUM,'S',JL,CLSUFF(JCH),XRNM,LLCOSP)
            ENDDO

          ELSE

!     Write on Arpege file.
            DO JL=1,NFLEV
              CALL FAIENC(IREP,INUM,'S',JL,CLSUFF(JCH),ZS(1,JL),LLCOSP)
            ENDDO
          ENDIF

        ENDDO
!     End of loop over fields.

!     Close files.
        CLOSE(INSOUR)

        IF (JMOIS.EQ.1) THEN
          CALL LFILAF(IREP,INUM,.TRUE.)
          LLIMST=.FALSE.
        ENDIF
        CALL FAIRME(IREP,INUM,'KEEP')

      ENDDO
!     End of loop over months.

      RETURN
      END SUBROUTINE INCLIB
