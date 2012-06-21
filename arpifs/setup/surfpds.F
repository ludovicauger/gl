      SUBROUTINE SURFPDS


      USE YOMLUN   , ONLY : NULOUT
      USE PARFPOS  , ONLY : JPOSVSO
      USE YOMAFN   , ONLY : CNLSM    ,CNGFIS   ,CNST     ,CNDST    ,
     &            CNCSSW   ,CNCDSW   ,CNSD     ,CNSR     ,CNBSR    ,
     &            CNAL     ,CNEMIS   ,CNSDOG   ,CNVEG    ,CNACOT   ,
     &            CNDPAT   ,CNIVEG   ,CNRSMIN  ,CNARG    ,CNSAB    ,
     &            CND2     ,CNLAI    ,CNZ0H    ,CNBAAL
      USE YOMFPC   , ONLY : NFPCLI
      USE YOMRFPDS , ONLY : CFPVSO   ,NFPVSO   ,NRFPOS   ,MFPGMO   ,
     &            MFPGNXO  ,MFPGNYO  ,MFPLSMO  ,MFPFISO  ,MFPCSTO  ,
     &            MFPCSWO  ,MFPSDO   ,MFPRSTO  ,MFPRSWO  ,MFPDSTO  ,
     &            MFPDSWO  ,MFPFISI  ,MFPALBO  ,MFPEMIO  ,MFPDEVO  ,
     &            MFPVEGO  ,MFPGZ0O  ,MFPANIO  ,MFPDIRO  ,MFPIVEGO ,
     &            MFPRSMINO,MFPARGO  ,MFPSABO  ,MFPD2O   ,MFPLAIO  ,
     &            MFPZ0HO  ,MFPBSRO  ,MFPBAALO

#ifdef DOC

!**** *SURFPDS*  - INITIALIZE FULL-POS AUXILARY FIELDS DESCRIPTORS

!     PURPOSE.
!     --------
!        INITIALIZE THE DESCRIPTORS OF THE AUXILARY FIELDS NEEDED FOR
!        HORIZONTAL POST-PROCESSING

!**   INTERFACE.
!     ----------
!       *CALL* *SURFPDS*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE.

!        IMPLICIT ARGUMENTS
!        --------------------
!        YOMRFPDS

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified : 96-01-15 R. El Khatib (to write out "real" wind in output 
!                   coordinates (x,y) in case of limited area output)
!        Modified : 96-12-13 R. El Khatib (output geometry needed in any case)
!        Modified : 97-07-23 by Cristina Madeira (ISBA Fields in FULL-POS)
!        Modified : 97-10-01 by Adam Dziedzic(ISBA schema Douville Fields in FULL-POS)
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!*       1. DEFAULT VALUES
!           --------------

      IPTR=0
      MFPLSMO  =-999
      MFPFISO  =-999
      MFPFISI  =-999
      MFPCSTO  =-999
      MFPCSWO  =-999
      MFPSDO   =-999
      MFPRSTO  =-999
      MFPRSWO  =-999
      MFPDSTO  =-999
      MFPDSWO  =-999
      MFPALBO  =-999
      MFPEMIO  =-999
      MFPDEVO  =-999
      MFPVEGO  =-999
      MFPGZ0O  =-999
      MFPANIO  =-999
      MFPDIRO  =-999
      MFPGMO   =-999
      MFPGNXO  =-999
      MFPGNYO  =-999
      MFPIVEGO =-999
      MFPRSMINO=-999
      MFPARGO  =-999
      MFPSABO  =-999
      MFPD2O   =-999
      MFPLAIO  =-999
      MFPZ0HO  =-999
      MFPBSRO  =-999
      MFPBAALO =-999
      DO J=1,JPOSVSO
        CFPVSO(J)=' '
      ENDDO


!*       2. CLIMATOLOGICAL OUTPUT FIELDS
!           ----------------------------


!*       2.1 LAND-SEA MASK AND SURF. GEOPOTENTIAL

      IPTR=IPTR+1
      CFPVSO(IPTR)=CNLSM
      MFPLSMO=IPTR
      IPTR=IPTR+1
      CFPVSO(IPTR)=CNGFIS
      MFPFISO=IPTR

!*       2.2 OTHER FIELDS

      IF (NFPCLI.GE.2) THEN
        IPTR=IPTR+1
        CFPVSO(IPTR)=CNST
        MFPCSTO=IPTR

        IPTR=IPTR+1
        CFPVSO(IPTR)=CNDST
        MFPDSTO=IPTR

        IPTR=IPTR+1
        CFPVSO(IPTR)=CNCSSW
        MFPCSWO=IPTR

        IPTR=IPTR+1
        CFPVSO(IPTR)=CNSD
        MFPSDO =IPTR

        IPTR=IPTR+1
        CFPVSO(IPTR)=CNCDSW
        MFPDSWO=IPTR

        IPTR=IPTR+1
        CFPVSO(IPTR)=CNAL
        MFPALBO=IPTR

        IPTR=IPTR+1
        CFPVSO(IPTR)=CNEMIS
        MFPEMIO=IPTR

        IPTR=IPTR+1
        CFPVSO(IPTR)=CNSDOG
        MFPDEVO=IPTR

        IPTR=IPTR+1
        CFPVSO(IPTR)=CNVEG
        MFPVEGO=IPTR

        IPTR=IPTR+1
        CFPVSO(IPTR)=CNSR
        MFPGZ0O=IPTR

        IPTR=IPTR+1
        CFPVSO(IPTR)=CNACOT
        MFPANIO=IPTR

        IPTR=IPTR+1
        CFPVSO(IPTR)=CNDPAT
        MFPDIRO=IPTR

        IF (NFPCLI.GE.3) THEN
          IPTR=IPTR+1
          CFPVSO(IPTR)=CNIVEG
          MFPIVEGO=IPTR

          IPTR=IPTR+1
          CFPVSO(IPTR)=CNRSMIN
          MFPRSMINO=IPTR

          IPTR=IPTR+1
          CFPVSO(IPTR)=CNARG
          MFPARGO=IPTR

          IPTR=IPTR+1
          CFPVSO(IPTR)=CNSAB
          MFPSABO=IPTR

          IPTR=IPTR+1
          CFPVSO(IPTR)=CND2
          MFPD2O=IPTR

          IPTR=IPTR+1
          CFPVSO(IPTR)=CNLAI
          MFPLAIO=IPTR

          IPTR=IPTR+1
          CFPVSO(IPTR)=CNZ0H
          MFPZ0HO=IPTR

          IPTR=IPTR+1
          CFPVSO(IPTR)=CNBSR
          MFPBSRO=IPTR

          IPTR=IPTR+1
          CFPVSO(IPTR)=CNBAAL
          MFPBAALO=IPTR

        ENDIF
      ENDIF

      NFPVSO=IPTR


!*       3. INTERPOLATED INPUT FIELDS
!           -------------------------

      IPTR=IPTR+1
      MFPFISI=IPTR

!*       4. OUTPUT GEOMETRY
!           ---------------

      IPTR=IPTR+1
      MFPGMO=IPTR
      IPTR=IPTR+1
      MFPGNXO=IPTR
      IPTR=IPTR+1
      MFPGNYO=IPTR

!*       5. TOTAL NUMBER OF FIELDS
!           ----------------------

      NRFPOS=IPTR

!*       6. PRINT FINAL VALUES
!           ------------------

      WRITE(UNIT=NULOUT,FMT='('' COMMON YOMRFPDS'')')
      WRITE(UNIT=NULOUT,FMT='('' NFPVSO = '',I2,'' NRFPOS = '',I2)')
     &   NFPVSO,NRFPOS
      WRITE(UNIT=NULOUT,FMT='('' MFPLSMO = '',I4,'' MFPFISO = '',I4,
     &     '' MFPCSTO = '',I4,'' MFPCSWO = '',I4,'' MFPSDO  = '',I4,
     &     '' MFPRSTO = '',I4)')
     &     MFPLSMO,MFPFISO,MFPCSTO,MFPCSWO,MFPSDO,MFPRSTO
      WRITE(UNIT=NULOUT,FMT='('' MFPRSWO = '',I4,'' MFPDSTO = '',I4,
     &     '' MFPDSWO = '',I4,'' MFPGMO  = '',I4,'' MFPGNXO = '',I4,
     &     '' MFPGNYO = '',I4,/,
     &     '' MFPIVEGO= '',I4,''MFPRSMINO= '',I4,'' MFPARGO = '',I4,
     &     '' MFPSABO = '',I4,'' MFPD2O  = '',I4,'' MFPLAIO = '',I4,/,
     &     '' MFPZ0HO = '',I4,''MFPBSRO   = '',I4,''MFPBAALO = '',I4)')
     &     MFPRSWO,MFPDSTO,MFPDSWO,MFPGMO,MFPGNXO,MFPGNYO,MFPIVEGO,
     &     MFPRSMINO,MFPARGO,MFPSABO,MFPD2O,MFPLAIO,MFPZ0HO,MFPBSRO,
     &     MFPBAALO
      WRITE(UNIT=NULOUT,FMT='('' MFPFISI = '',I4)') MFPFISI
      IF (NFPVSO.GT.0) THEN
        WRITE(UNIT=NULOUT,FMT='('' (JF CFPVSO)'')')
        WRITE(UNIT=NULOUT,FMT='(6('' ('',I2,1X,A16,'')''))')
     &   (JF, CFPVSO(JF), JF=1, NFPVSO)
      ENDIF

      RETURN
      END SUBROUTINE SURFPDS
