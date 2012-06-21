      SUBROUTINE SCALJGS

!**** *SCALJGS*  - DEFINE INNER PRODUCT FOR JG IN SPECTRAL SPACE

!     Purpose.
!     --------
!     DEFINE THE INNER PRODUCT FOR THE MINIMIZATION

!**   Interface.
!     ----------
!        *CALL* *SCALJGS

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Bill Heckley           *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-02-01
!        BILL HECKLEY  3/06/91  - VERTICAL CORRELATIONS
!        BILL HECKLEY  21/02/92 - Vertical coupling now done in terms
!                                 of eigenvectors.
!        LARS ISAKSEN  06/06/95 - Reordering of spectral arrays
!        MODIFIED M. Hamrud  95-12-15 remove NCNTVAR=3,NFGM .ne. 1,cleaning
!        LARS ISAKSEN  05/05/96 - Adapted for Message Passing
!        Mike Fisher   01/08/96 - Remove RLAPIN from the inner product
!        Elias Holm    15/12/97 - Ozone included
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSMAX    ,NSPEC2   ,NUMP
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NCNTVAR
      USE YOMCOS   , ONLY : NGMCOS   ,NGSJGPNT ,NGSVRPNT ,NGSDVPNT ,
     &            NGSTTPNT ,NGSQQPNT ,NGSO3PNT ,NGSPSPNT
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,
     &            SPO3     ,SPSP
      USE YOMLAP   , ONLY : NASM0    ,NVALUE   ,MYMS
      USE YOMJG    , ONLY : FGSCNM
      USE YOMMP    , ONLY : MYLEVS   ,NPSP

      IMPLICIT LOGICAL(L)

      REAL ZMFACTA(NSPEC2)
!    -------------------------------------------------------------

!       0. DEFINE HELP ARRAY 
!          -----------------

      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        ZMFACT=1.+REAL(MIN(1,IM))
        ZMFACTA(NASM0(IM):NASM0(IM)+2*(NSMAX+1-IM)-1)=ZMFACT
      ENDDO

      IF (NCNTVAR.EQ.1) THEN

!*      1.    CONTROL VARIABLES ARE MODEL VARIABLES
!              -------------------------------------

!*      1.1   VORTICITY FIELD
!              ---------------

        IF(NGMCOS(NGSJGPNT,NGSVRPNT).EQ.2)THEN
          DO JSP=1,NSPEC2
            IN=NVALUE(JSP)
            DO JLEV=1,NFLEVL
              ILEVO=MYLEVS(JLEV)
              SPVOR(JLEV,JSP) = FGSCNM(ILEVO,IN)*
     &                          SPVOR(JLEV,JSP)**2*ZMFACTA(JSP)
            ENDDO
          ENDDO
        ENDIF

!*       1.2   DIVERGENCE FIELD
!              ----------------

        IF(NGMCOS(NGSJGPNT,NGSDVPNT).EQ.2)THEN
          DO JSP=1,NSPEC2
            IN=NVALUE(JSP)
            DO JLEV=1,NFLEVL
              ILEVO=MYLEVS(JLEV)+NFLEVG
              SPDIV(JLEV,JSP) = FGSCNM(ILEVO,IN)*
     &                          SPDIV(JLEV,JSP)**2*ZMFACTA(JSP)
            ENDDO
          ENDDO
        ENDIF

!*       1.3   Mass field P
!              ------------

        IF(NGMCOS(NGSJGPNT,NGSTTPNT).EQ.2 )THEN
          DO JSP=1,NSPEC2
            IN=NVALUE(JSP)
            DO JLEV=1,NFLEVL
              ILEVO=MYLEVS(JLEV)+2*NFLEVG
              SPT(JLEV,JSP)= FGSCNM(ILEVO,IN)*
     &                       SPT(JLEV,JSP)**2*ZMFACTA(JSP)
            ENDDO
          ENDDO
        ENDIF

!*      1.4    SPECIFIC HUMIDITY FIELD
!              -----------------------

        IF(NGMCOS(NGSJGPNT,NGSQQPNT).EQ.2)THEN
          DO JSP=1,NSPEC2
            IN=NVALUE(JSP)
            DO JLEV=1,NFLEVL
              ILEVO=MYLEVS(JLEV)+3*NFLEVG
              SPQ(JLEV,JSP)= FGSCNM(ILEVO,IN)*
     &                       SPQ(JLEV,JSP)**2*ZMFACTA(JSP)
            ENDDO
          ENDDO
        ENDIF

!*      1.5    OZONE FIELD
!              -----------

        IF(NGMCOS(NGSJGPNT,NGSO3PNT).EQ.2)THEN
          DO JSP=1,NSPEC2
            IN=NVALUE(JSP)
            DO JLEV=1,NFLEVL
              ILEVO=MYLEVS(JLEV)+5*NFLEVG+1
              SPO3(JLEV,JSP)= FGSCNM(ILEVO,IN)*
     &                       SPO3(JLEV,JSP)**2*ZMFACTA(JSP)
            ENDDO
          ENDDO
        ENDIF

!*      1.6   SURFACE PRESSURE FIELD
!              ----------------------

        IF(NGMCOS(NGSJGPNT,NGSPSPNT).EQ.2.AND.NPSP.EQ.1)THEN
          DO JSP=1,NSPEC2
            IN=NVALUE(JSP)
            SPSP(JSP) = FGSCNM(5*NFLEVG+1,IN)*SPSP(JSP)**2*ZMFACTA(JSP)
          ENDDO
        ENDIF

!    -------------------------------------------------------------

      ELSEIF (NCNTVAR.EQ.2) THEN

!*       2.    CONTROL VARIABLES ARE NORMALIZED DEPARTURES OF MODEL
!              VARIABLES FROM BACKGROUND FIELD
!              ----------------------------------------------------

!*      2.1   VORTICITY FIELD
!             ---------------

        IF(NGMCOS(NGSJGPNT,NGSVRPNT).EQ.2)THEN
          DO JSP=1,NSPEC2
            DO JLEV=1,NFLEVL
              SPVOR(JLEV,JSP) = ZMFACTA(JSP)
            ENDDO
          ENDDO
        ENDIF

!*      2.2   DIVERGENCE FIELD
!             ----------------

        IF(NGMCOS(NGSJGPNT,NGSDVPNT).EQ.2)THEN
          DO JSP=1,NSPEC2
            DO JLEV=1,NFLEVL
              SPDIV(JLEV,JSP) = ZMFACTA(JSP)
            ENDDO
          ENDDO
        ENDIF

!*      2.3   Mass field P
!             ------------

        IF(NGMCOS(NGSJGPNT,NGSTTPNT).EQ.2)THEN
          DO JSP=1,NSPEC2
            DO JLEV=1,NFLEVL
              SPT(JLEV,JSP) = ZMFACTA(JSP)
            ENDDO
          ENDDO
        ENDIF

!*      2.4   SPECIFIC HUMIDITY FIELD
!             -----------------------

        IF(NGMCOS(NGSJGPNT,NGSQQPNT).EQ.2)THEN
          DO JSP=1,NSPEC2
            DO JLEV=1,NFLEVL
              SPQ(JLEV,JSP) = ZMFACTA(JSP)
            ENDDO
          ENDDO
        ENDIF

!*      2.5    OZONE FIELD
!              -----------

        IF(NGMCOS(NGSJGPNT,NGSO3PNT).EQ.2)THEN
          DO JSP=1,NSPEC2
            DO JLEV=1,NFLEVL
              SPO3(JLEV,JSP) = ZMFACTA(JSP)
            ENDDO
          ENDDO
        ENDIF


!*      2.6   SURFACE PRESSURE FIELD
!             ----------------------

        IF(NGMCOS(NGSJGPNT,NGSPSPNT).EQ.2.AND.NPSP.EQ.1)THEN
          DO JSP=1,NSPEC2
            SPSP(JSP) = ZMFACTA(JSP)
          ENDDO
        ENDIF

!    -------------------------------------------------------------

      ELSE

        WRITE (NULOUT,'('' ERROR IN SCALJGS: ERRONEOUS CHOICE OF'',
     &        '' CONTROL VARIABLE. NCNTVAR ='',I5)') NCNTVAR
        CALL ABOR1('SCALJGS: ABOR1 CALLED')

      ENDIF

!    -------------------------------------------------------------

      RETURN
      END SUBROUTINE SCALJGS
