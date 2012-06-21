      SUBROUTINE DIWRSPE_C(KIOPROC,KNUM,KIND,KLEV,KSPEC2,PSPEC)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NPTRLL   ,NBSETLEV ,
     &            NBSETSP
      USE YOMMPG   , ONLY : NPOSSP   ,NDIM0G
      USE YOMTAG   , ONLY : MTAGDISTSP
      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,NSPEC2G  ,NSPEC2
      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,NPRINTLEV
      USE YOMMPI   , ONLY : MREALT

#ifdef DOC

!**** *DIWRSPE*  - SEND OR RECEIVE SPECTRAL DATA (OUTPUT)

!     Purpose.
!     --------
!           ARPEGE file.

!**   Interface.
!     ----------
!        *CALL* *DIWRSPE_C(.....)*

!        Explicit arguments :
!        --------------------
      - KIOPROC      : number of the IO node
!           - KNUM (INPUT) : ARPEGE file number
!           - KIND (INPUT) : 0 -> SEND
!                            1 -> RECV
!           - KLEV (INPUT) : level
!           - PSPEC [INPUT (krcv=0) / OUTPUT (krcv=1)] : spectral field

!        Implicit arguments :
!        --------------------
!        The spectral fields of the model.

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 96-01-01
!        Modified : 97-12-08 R. El Khatib NPRINTLEV
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


      REAL PSPEC(KSPEC2)
      REAL ZSPTMPG(NSPEC2G)

      IF (KSPEC2.GT.NSPEC2G) THEN
        WRITE(NULOUT,*) 
     &   ' ERROR IN DIWRSPE_C : KSPEC2=',KSPEC2,' >NSPEC2G=',NSPEC2G
        CALL ABOR1('DIWRSPE : ERROR IN DIWRSPE_C')
      ENDIF

      IF (KLEV.EQ.0) THEN
        IBSET=NBSETSP
        ILEVEL=1
      ELSE
        IBSET=NBSETLEV(KLEV)
        ILOCLV=KLEV-NPTRLL(NBSETLEV(KLEV))+1
        ILEVEL=KLEV
      ENDIF

      IPARAM=KNUM

      IF (KIND.EQ.0) THEN

!     distribute field to output node

        IF (NSPEC2.GT.0) THEN
          ITAG=MTAGDISTSP+(IPARAM*NFLEVG+ILEVEL)*NPROC+MYPROC
          IF (NPROC.GT.1)THEN
            CALL MPE_SEND(PSPEC,NSPEC2,MREALT,KIOPROC,ITAG,0,0,0,IERR)
            IF (NPRINTLEV.EQ.2) THEN
              WRITE(NULOUT,*) 'DIWRSPE : ',MYPROC,' send spectral field'
     &       ,' num ',IPARAM,' to ',KIOPROC,' with tag ',ITAG
            ENDIF 
            IF (IERR.LT.0) CALL ABOR1('DIWRSPE : ERROR IN MPE_SEND')
          ENDIF
        ENDIF
      ENDIF

      IF (KIND.EQ.1) THEN

!     receive spectral field

        DO JA=1,NPROCA
          ILEN=NPOSSP(JA+1)-NPOSSP(JA)
          IF ( ILEN.GT.0 ) THEN
            ISND=(IBSET-1)*NPROCA + JA
            ITAG=MTAGDISTSP+(IPARAM*NFLEVG+ILEVEL)*NPROC+ISND
            IF ((NPROC.GT.1).AND.(NPRCIDS(ISND).NE.MYPROC)) THEN
              CALL MPE_RECV(PSPEC(NPOSSP(JA)),ILEN,MREALT,
     &        NPRCIDS(ISND),ITAG,0,0,0,ILENR,ISENDER,ITAGR,IERR)
              IF (NPRINTLEV.EQ.2) THEN
                WRITE(NULOUT,*) 'DIWRSPE : recv spectral field',
     &        ' num ',IPARAM,' from ',ISENDER,' with tag ',ITAGR
              ENDIF
              IF (IERR.LT.0) CALL ABOR1('DIWRSPE : ERROR IN MPE_RECV')
            ENDIF
          ENDIF
        ENDDO

!       reorder spectral field into required ARPEGE format

        II=0
        DO JN=0,NSMAX
          DO JM=-JN,JN
            IM=ABS(JM)
            ISP=NDIM0G(IM)+(JN-IM)*2
            IF (JM.LT.0) ISP=ISP + 1
            II=II + 1
            ZSPTMPG(II)=PSPEC(ISP)
          ENDDO
        ENDDO

        DO JSP=1,NSPEC2G
          PSPEC(JSP)=ZSPTMPG(JSP)
        ENDDO

      ENDIF

      RETURN
      END SUBROUTINE DIWRSPE_C
