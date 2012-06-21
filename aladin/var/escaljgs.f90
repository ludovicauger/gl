      SUBROUTINE ESCALJGS

!**** *ESCALJGS*  - DEFINE INNER PRODUCT FOR JG IN SPECTRAL SPACE
!                              FOR ALADIN

!     Purpose.
!     --------
!     DEFINE THE INNER PRODUCT FOR THE MINIMIZATION

!**   Interface.
!     ----------
!        *CALL* *ESCALJGS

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
!        Samir Issara  *CNRM/GMAP/EXT* (based on scaljgs)

!     Modifications.
!     --------------
!        Original : 97-05-05
!        Modified : 97-11-10 A. Horanyi adapted to the new environment 
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSMAX    ,NSPEC2   ,
     &            NUMP     ,NMSMAX
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NCNTVAR
      USE YOMCOS   , ONLY : NGMCOS   ,NGSJGPNT ,NGSVRPNT ,NGSDVPNT ,
     &            NGSTTPNT ,NGSQQPNT ,NGSPSPNT
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,SPSP
      USE YOMLAP   , ONLY : NASM0    ,NVALUE   ,MYMS
      USE YEMLAP   , ONLY : MVALUE
      USE YOMJG    , ONLY : FGSCNM
      USE YOMMP    , ONLY : MYLEVS   ,NPSP

      IMPLICIT LOGICAL(L)

#include "fkstar.h"

!    -------------------------------------------------------------

      IF (NCNTVAR.EQ.1) THEN

!*      1.    CONTROL VARIABLES ARE MODEL VARIABLES
!              -------------------------------------

!*      1.1   VORTICITY FIELD
!              ---------------

        IF(NGMCOS(NGSJGPNT,NGSVRPNT).EQ.2)THEN
          DO JSP=1,NSPEC2
            IN=NVALUE(JSP)
            IM=MVALUE(JSP)
            IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
            DO JLEV=1,NFLEVL
              ILEVO=MYLEVS(JLEV)
              SPVOR(JLEV,JSP) = FGSCNM(ILEVO,IKSTAR)*
     &                          SPVOR(JLEV,JSP)**2
            ENDDO
          ENDDO
        ENDIF

!*       1.2   DIVERGENCE FIELD
!              ----------------

        IF(NGMCOS(NGSJGPNT,NGSDVPNT).EQ.2)THEN
          DO JSP=1,NSPEC2
            IN=NVALUE(JSP)
            IM=MVALUE(JSP)
            IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
            DO JLEV=1,NFLEVL
              ILEVO=MYLEVS(JLEV)+NFLEVG
              SPDIV(JLEV,JSP) = FGSCNM(ILEVO,IKSTAR)*
     &                          SPDIV(JLEV,JSP)**2
            ENDDO
          ENDDO
        ENDIF

!*       1.3   Mass field P
!              ------------

        IF(NGMCOS(NGSJGPNT,NGSTTPNT).EQ.2 )THEN
          DO JSP=1,NSPEC2
            IN=NVALUE(JSP)
            IM=MVALUE(JSP)
            IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
            DO JLEV=1,NFLEVL
              ILEVO=MYLEVS(JLEV)+2*NFLEVG
              SPT(JLEV,JSP)= FGSCNM(ILEVO,IKSTAR)*
     &                       SPT(JLEV,JSP)**2
            ENDDO
          ENDDO
        ENDIF

!*      1.4   SPECIFIC HUMIDITY FIELD
!              -----------------------

        IF(NGMCOS(NGSJGPNT,NGSQQPNT).EQ.2)THEN
          DO JSP=1,NSPEC2
            IN=NVALUE(JSP)
            IM=MVALUE(JSP)
            IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
            DO JLEV=1,NFLEVL
              ILEVO=MYLEVS(JLEV)+3*NFLEVG
              SPQ(JLEV,JSP)= FGSCNM(ILEVO,IKSTAR)*
     &                       SPQ(JLEV,JSP)**2
            ENDDO
          ENDDO
        ENDIF


!*      1.5   SURFACE PRESSURE FIELD
!              ----------------------

        IF(NGMCOS(NGSJGPNT,NGSPSPNT).EQ.2.AND.NPSP.EQ.1)THEN
          DO JSP=1,NSPEC2
            IN=NVALUE(JSP)
            IM=MVALUE(JSP)
            IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
            SPSP(JSP) = FGSCNM(5*NFLEVG+1,IKSTAR)*SPSP(JSP)**2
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
              SPVOR(JLEV,JSP) = 1.
            ENDDO
          ENDDO
        ENDIF

!*      2.2   DIVERGENCE FIELD
!             ----------------

        IF(NGMCOS(NGSJGPNT,NGSDVPNT).EQ.2)THEN
          DO JSP=1,NSPEC2
            DO JLEV=1,NFLEVL
              SPDIV(JLEV,JSP) = 1.
            ENDDO
          ENDDO
        ENDIF

!*      2.3   Mass field P
!             ------------

        IF(NGMCOS(NGSJGPNT,NGSTTPNT).EQ.2)THEN
          DO JSP=1,NSPEC2
            DO JLEV=1,NFLEVL
              SPT(JLEV,JSP) = 1.
            ENDDO
          ENDDO
        ENDIF

!*      2.4   SPECIFIC HUMIDITY FIELD
!             -----------------------

        IF(NGMCOS(NGSJGPNT,NGSQQPNT).EQ.2)THEN
          DO JSP=1,NSPEC2
            DO JLEV=1,NFLEVL
              SPQ(JLEV,JSP) = 1.
            ENDDO
          ENDDO
        ENDIF


!*      2.5   SURFACE PRESSURE FIELD
!             ----------------------

        IF(NGMCOS(NGSJGPNT,NGSPSPNT).EQ.2.AND.NPSP.EQ.1)THEN
          DO JSP=1,NSPEC2
            SPSP(JSP) = 1.
          ENDDO
        ENDIF

!    -------------------------------------------------------------

      ELSE

        WRITE (NULOUT,'('' ERROR IN SCALJGS: ERRONEOUS CHOICE OF'',
     &        '' CONTROL VARIABLE. NCNTVAR ='',I5)') NCNTVAR
        CALL ABOR1('ESCALJGS: ABOR1 CALLED')

      ENDIF

!    -------------------------------------------------------------

      RETURN
      END SUBROUTINE ESCALJGS
