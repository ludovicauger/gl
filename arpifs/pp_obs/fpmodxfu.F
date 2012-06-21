      SUBROUTINE FPMODXFU


      USE YOMCT0   , ONLY : LIOXFU
      USE YOMDIM   , ONLY : NFLEV
      USE YOMAFN   , ONLY : CNXLSP   ,CNXCP    ,CNXLSS   ,CNXCSF
      USE YOMFPC   , ONLY : C1FPXFU
      USE YOMIOS   , ONLY : NIOXFU   ,NBLIOXF  ,NIOBFXF  ,NPCKFXF  ,
     &            NEXPBXF
      USE YOMXFU   , ONLY : NFDXFU   ,LTXPLC   ,LTXPLS
      USE YOMXFUB  , ONLY : NLENXFUB ,XFUBUF   ,NSTAXFUB
      USE PTRXFU   , ONLY : MXPLCL   ,MXPLSL   ,MXPLCN   ,MXPLSN

#ifdef DOC

!**** *FPMODXFU*  - Preliminary modification of instantaneous fluxes 
!                   for Post-Processing
!     PURPOSE.
!     --------
!        To prepare input fields before horizontal interpolations

!**   INTERFACE.
!     ----------
!       *CALL* *FPMODXFU*

!        EXPLICIT ARGUMENTS
!        --------------------
!           None

!        IMPLICIT ARGUMENTS
!        --------------------
!        NONE.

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
!        ORIGINAL : 96-08-06
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      INTEGER IFLDPTR(NFDXFU)


!*    1. FIND FIELDS TO MODIFY 
!        ---------------------

      IFLD=0
      IF (INDEX(C1FPXFU,CNXLSP).NE.0) THEN   ! Large scale rain
        IFLD=IFLD+1
        IF (LTXPLS)THEN
          IFLDPTR(IFLD)=NFLEV+MXPLSL 
        ELSE
          IFLDPTR(IFLD)=MXPLSL
        ENDIF
      ENDIF
      IF (INDEX(C1FPXFU,CNXCP).NE.0) THEN    ! Convective rain
        IFLD=IFLD+1
        IF (LTXPLC)THEN
          IFLDPTR(IFLD)=NFLEV+MXPLCL 
        ELSE
          IFLDPTR(IFLD)=MXPLCL
        ENDIF
      ENDIF
      IF (INDEX(C1FPXFU,CNXLSS).NE.0) THEN   ! Large Scale Snow fall
        IFLD=IFLD+1
        IF (LTXPLS)THEN
          IFLDPTR(IFLD)=NFLEV+MXPLSN 
        ELSE
          IFLDPTR(IFLD)=MXPLSN
        ENDIF
      ENDIF
      IF (INDEX(C1FPXFU,CNXCSF).NE.0) THEN   ! Convective  Snow fall
        IFLD=IFLD+1
        IF (LTXPLC)THEN
          IFLDPTR(IFLD)=NFLEV+MXPLCN 
        ELSE
          IFLDPTR(IFLD)=MXPLCN
        ENDIF
      ENDIF

!*    2. MODIFY FIELDS 
!        -------------

      IF (IFLD.GT.0) THEN     
        CALL FPMODPREC(IFLD,NIOXFU,NIOBFXF,NBLIOXF,LIOXFU,XFUBUF,
     &                 NLENXFUB,NSTAXFUB,IFLDPTR,NPCKFXF,NEXPBXF,
     &                 NFDXFU)
      ENDIF


      RETURN
      END SUBROUTINE FPMODXFU
