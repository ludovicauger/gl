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
!        Modified : 99-11-05 C. Fischer phase with CY21T2_r5
!        Modified : 01-03-16 C. Fischer fgscnm now a f90 structure
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSMAX    ,NSPEC2   ,&
            &NUMP     ,NMSMAX
USE YOMLUN   , ONLY : NULERR
USE YOMCT0   , ONLY : NCNTVAR
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,SPSP
USE YOMLAP   , ONLY : NASM0    ,NVALUE   ,MYMS
USE YEMLAP   , ONLY : MVALUE
USE YOMJG    , ONLY : FGSCNM
USE YOMMP    , ONLY : MYLEVS   ,NPSP


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: IKSTAR, ILEVO, IM, IN, JLEV, JSP


#include "fkstar.h"

!    -------------------------------------------------------------

IF (NCNTVAR == 1) THEN

!*      1.    CONTROL VARIABLES ARE MODEL VARIABLES
!              -------------------------------------

!*      1.1   VORTICITY FIELD
!              ---------------

  DO JSP=1,NSPEC2
    IN=NVALUE(JSP)
    IM=MVALUE(JSP)
    IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
    DO JLEV=1,NFLEVL
      ILEVO=MYLEVS(JLEV)
      SPVOR(JLEV,JSP) = FGSCNM%VOR(ILEVO,IKSTAR)*SPVOR(JLEV,JSP)**2
    ENDDO
  ENDDO

!*       1.2   DIVERGENCE FIELD
!              ----------------

  DO JSP=1,NSPEC2
    IN=NVALUE(JSP)
    IM=MVALUE(JSP)
    IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
    DO JLEV=1,NFLEVL
      ILEVO=MYLEVS(JLEV)
      SPDIV(JLEV,JSP) = FGSCNM%DIV(ILEVO,IKSTAR)*SPDIV(JLEV,JSP)**2
    ENDDO
  ENDDO

!*       1.3   Mass field P
!              ------------

  DO JSP=1,NSPEC2
    IN=NVALUE(JSP)
    IM=MVALUE(JSP)
    IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
    DO JLEV=1,NFLEVL
      ILEVO=MYLEVS(JLEV)
      SPT(JLEV,JSP)= FGSCNM%TU(ILEVO,IKSTAR)*SPT(JLEV,JSP)**2
    ENDDO
  ENDDO

!*      1.4   SPECIFIC HUMIDITY FIELD
!              -----------------------

  DO JSP=1,NSPEC2
    IN=NVALUE(JSP)
    IM=MVALUE(JSP)
    IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
    DO JLEV=1,NFLEVL
      ILEVO=MYLEVS(JLEV)
      SPQ(JLEV,JSP)= FGSCNM%Q(ILEVO,IKSTAR)*SPQ(JLEV,JSP)**2
    ENDDO
  ENDDO


!*      1.5   SURFACE PRESSURE FIELD
!              ----------------------

  IF(NPSP == 1)THEN
    DO JSP=1,NSPEC2
      IN=NVALUE(JSP)
      IM=MVALUE(JSP)
      IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
      SPSP(JSP) = FGSCNM%PSU(IKSTAR)*SPSP(JSP)**2
    ENDDO
  ENDIF


!    -------------------------------------------------------------

ELSEIF (NCNTVAR == 2) THEN

!*       2.    CONTROL VARIABLES ARE NORMALIZED DEPARTURES OF MODEL
!              VARIABLES FROM BACKGROUND FIELD
!              ----------------------------------------------------

!*      2.1   VORTICITY FIELD
!             ---------------


  DO JSP=1,NSPEC2
    DO JLEV=1,NFLEVL
      SPVOR(JLEV,JSP) = _ONE_
    ENDDO
  ENDDO

!*      2.2   DIVERGENCE FIELD
!             ----------------

  DO JSP=1,NSPEC2
    DO JLEV=1,NFLEVL
      SPDIV(JLEV,JSP) = _ONE_
    ENDDO
  ENDDO

!*      2.3   Mass field P
!             ------------

  DO JSP=1,NSPEC2
    DO JLEV=1,NFLEVL
      SPT(JLEV,JSP) = _ONE_
    ENDDO
  ENDDO

!*      2.4   SPECIFIC HUMIDITY FIELD
!             -----------------------

  DO JSP=1,NSPEC2
    DO JLEV=1,NFLEVL
      SPQ(JLEV,JSP) = _ONE_
    ENDDO
  ENDDO


!*      2.5   SURFACE PRESSURE FIELD
!             ----------------------

  IF(NPSP == 1)THEN
    DO JSP=1,NSPEC2
      SPSP(JSP) = _ONE_
    ENDDO
  ENDIF

!    -------------------------------------------------------------

ELSE

  WRITE (NULERR,'('' ERROR IN ESCALJGS: ERRONEOUS CHOICE OF'',&
   &'' CONTROL VARIABLE. NCNTVAR ='',I5)') NCNTVAR
  CALL ABOR1('ESCALJGS: ABOR1 CALLED')

ENDIF

!    -------------------------------------------------------------

RETURN
END SUBROUTINE ESCALJGS
