      SUBROUTINE FPNORMDM(KCPRINT,CDTYPE,KFPLEV,KFLD,KDOM,PREAL,
     &           PMEANLOC,PMINLOC,PMAXLOC)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NPROC, LELAM, LMESSP
      USE YOMAFN   , ONLY : CNAM3DS  ,CNAM2DS  ,CNAMPDS  ,CNAMCDS  ,
     &            CNAMXDS
      USE YOMFPC   , ONLY : CFPFMT   ,CFPDOM   ,NFPDOM   ,NDOMFP
      USE YOMFPD   , ONLY : NLAT     ,NLON     ,NFPSIZEG ,NFPD1
      USE YOMFPG   , ONLY : NFPRGRI  ,NFPRGPG
      USE YOMFPIOS , ONLY : NFPXFLD 
      USE YOMMP    , ONLY : MYPROC

#ifdef DOC

!**** FPNORMDM ** - COMPUTE + PRINT NORMS OF THE HORIZONTALLY POST-PROCESSED FIELDS 

!     PURPOSE.
!     --------
!        To print out mean value and extrema of the 
!        horizontally post-processed fields
!        This routine only computes the norms, or only prints the norms    

!**   INTERFACE.
!     ----------
!       *CALL* *FPNORMDM*

!        EXPLICIT ARGUMENTS
!        --------------------
!        INPUT ARGUMENTS :
!          KCPRINT: If 0 only compute norms into PMEANLOC, PMINLOC, PMAXLOC
!                   If 1 only print norms from input arguments
!          CDTYPE : kind of field 
!          KFPLEV : "post-processing level" to be written out ; 
!                   if negative then the field is a surface field
!          KFLD   : field index in tables
!          KDOM   : subdomain index in tables
!          PREAL  : data array
!
!        INPUT / OUTPUT ARGUMENTS :
!          PMEANLOC : mean value of field 
!          PMINLOC  : min value of field
!          PMAXLOC  : max value of field

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 95-10-05
!        Modified : 98-06-02 (from FPNORM) by Jean Latour (Valparaiso Team) 
!        Modified 98-08-10 by K. YESSAD: removal of LFPOLE option.
!         - removal of LFPOLE in YOMFPG and code under LFPOLE.
!
!     ----------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      CHARACTER*1 CDTYPE
      INTEGER  KFPLEV, KFLD, KDOM
      REAL PREAL(NFPD1)
      REAL PMEANLOC, PMINLOC, PMAXLOC
      REAL ZMEAN, ZMIN, ZMAX

!     ------------------------------------------------------------------

!*       1. PREPARATIONS
!           ------------

      IF (KCPRINT .EQ. 0) THEN

      IF (CFPFMT.EQ.'GAUSS'.OR.
     &  (CFPFMT.EQ.'MODEL'.AND..NOT.LELAM)) THEN

        INP=NFPRGPG

      ELSEIF ((CFPFMT.EQ.'LELAM'.AND.NDOMFP.NE.0).OR.
     &              (CFPFMT.EQ.'MODEL'.AND.LELAM)) THEN
        INP=NLAT(1)*NLON(1)
      ELSE
        INP=NFPSIZEG(KDOM)
      ENDIF

!*       2. COMPUTATIONS
!           ------------

      PMEANLOC=SSUM(INP,PREAL,1)/REAL(INP)
      PMINLOC=MINVAL(PREAL(1:INP))
      PMAXLOC=MAXVAL(PREAL(1:INP))

      ELSEIF (KCPRINT .EQ.1) THEN

      ZMEAN = PMEANLOC
      ZMIN = PMINLOC
      ZMAX = PMAXLOC

      LLUPPER=KFPLEV.GE.0
      IF (LLUPPER) THEN
        IF (CDTYPE.EQ.'P'.OR.CDTYPE.EQ.'H') THEN
          WRITE(NULOUT,FMT='(1X, A1,I5.5,A12,''/'',A7,'' : '',
     &     3(E21.15,1X))')
     &     CDTYPE,KFPLEV,CNAM3DS(KFLD),CFPDOM(KDOM),ZMEAN,ZMIN,ZMAX
        ELSE
          WRITE(NULOUT,FMT='(1X, A1,I3.3,A12,''/'',A7,'' : '',
     &     3(E21.15,1X))')
     &     CDTYPE,KFPLEV,CNAM3DS(KFLD),CFPDOM(KDOM),ZMEAN,ZMIN,ZMAX
        ENDIF
      ELSE
        IF (CDTYPE.EQ.'2') THEN
          WRITE(NULOUT,FMT='(1X, A16,''/'',A7,'' : '',
     &     3(E21.15,1X))') CNAM2DS(KFLD),CFPDOM(KDOM),ZMEAN,ZMIN,ZMAX
        ELSEIF (CDTYPE.EQ.'P') THEN
          WRITE(NULOUT,FMT='(1X, A4, A12,''/'',A7,'' : '',
     &     3(E21.15,1X))') CNAMPDS(KFLD)(1:4),CNAMPDS(KFLD)(5:),
     &     CFPDOM(KDOM),ZMEAN,ZMIN,ZMAX
        ELSEIF (CDTYPE.EQ.'C') THEN
          WRITE(NULOUT,FMT='(1X, A4, A12,''/'',A7,'' : '',
     &     3(E21.15,1X))') CNAMCDS(KFLD)(1:4),CNAMCDS(KFLD)(5:),
     &     CFPDOM(KDOM),ZMEAN,ZMIN,ZMAX
        ELSEIF (CDTYPE.EQ.'X') THEN
          WRITE(NULOUT,FMT='(1X, A4, A12,''/'',A7,'' : '',
     &     3(E21.15,1X))') CNAMXDS(KFLD)(1:4),CNAMXDS(KFLD)(5:),
     &     CFPDOM(KDOM),ZMEAN,ZMIN,ZMAX
        ELSE
          CALL ABOR1('INTERNAL ERROR IN FPNORMS')
        ENDIF
      ENDIF

      ENDIF    ! KCPRINT test

      RETURN
      END SUBROUTINE FPNORMDM

