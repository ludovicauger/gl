      SUBROUTINE FPMODCFU


      USE YOMCT0   , ONLY : LIOCFU
      USE YOMDIM   , ONLY : NFLEV
      USE YOMAFN   , ONLY : CNCLSP   ,CNCCP    ,CNCLSS   ,CNCCSF
      USE YOMFPC   , ONLY : C1FPCFU
      USE YOMIOS   , ONLY : NIOCFU   ,NBLIOCF  ,NIOBFCF  ,NPCKFCF  ,
     &            NEXPBCF
      USE YOMCFU   , ONLY : NFDCFU   ,LTFPLC   ,LTFPLS
      USE YOMGFUB  , ONLY : NLENGFUB ,GFUBUF   ,NSTAGFUB
      USE PTRGFU   , ONLY : MFPLCL   ,MFPLSL   ,MFPLCN   ,MFPLSN

#ifdef DOC

!**** *FPMODCFU*  - Preliminary modification of cumulated fluxes 
!                   for Post-Processing
!     PURPOSE.
!     --------
!        To prepare input fields before horizontal interpolations

!**   INTERFACE.
!     ----------
!       *CALL* *FPMODCFU*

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

      INTEGER IFLDPTR(NFDCFU)


!*    1. FIND FIELDS TO MODIFY 
!        ---------------------

      IFLD=0
      IF (INDEX(C1FPCFU,CNCLSP).NE.0) THEN   ! Large scale rain
        IFLD=IFLD+1
        IF (LTFPLS)THEN
          IFLDPTR(IFLD)=NFLEV+MFPLSL 
        ELSE
          IFLDPTR(IFLD)=MFPLSL
        ENDIF
      ENDIF
      IF (INDEX(C1FPCFU,CNCCP).NE.0) THEN    ! Convective rain
        IFLD=IFLD+1
        IF (LTFPLC)THEN
          IFLDPTR(IFLD)=NFLEV+MFPLCL 
        ELSE
          IFLDPTR(IFLD)=MFPLCL
        ENDIF
      ENDIF
      IF (INDEX(C1FPCFU,CNCLSS).NE.0) THEN   ! Large Scale Snow fall
        IFLD=IFLD+1
        IF (LTFPLS)THEN
          IFLDPTR(IFLD)=NFLEV+MFPLSN 
        ELSE
          IFLDPTR(IFLD)=MFPLSN
        ENDIF
      ENDIF
      IF (INDEX(C1FPCFU,CNCCSF).NE.0) THEN   ! Convective  Snow fall
        IFLD=IFLD+1
        IF (LTFPLC)THEN
          IFLDPTR(IFLD)=NFLEV+MFPLCN 
        ELSE
          IFLDPTR(IFLD)=MFPLCN
        ENDIF
      ENDIF

!*    2. MODIFY FIELDS 
!        -------------

      IF (IFLD.GT.0) THEN 
        CALL FPMODPREC(IFLD,NIOCFU,NIOBFCF,NBLIOCF,LIOCFU,GFUBUF,
     &                 NLENGFUB,NSTAGFUB,IFLDPTR,NPCKFCF,NEXPBCF,
     &                 NFDCFU)
      ENDIF


      RETURN
      END SUBROUTINE FPMODCFU
