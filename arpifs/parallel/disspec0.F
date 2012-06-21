      SUBROUTINE DISSPEC0(KNUM,KIND,KLEV,KSPEC2,PSPEC,LDREADBL)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETB   ,NPTRLL   ,
     &            NBSETLEV ,NBSETSP
      USE YOMOP    , ONLY : NASPIO
      USE YOMMPG   , ONLY : NPOSSP
      USE YOMDIM   , ONLY : NFLEVG   ,NSPEC2G  ,NSPEC2   ,NS3D     ,NS2D
      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,NPRINTLEV
      USE YOMTAG   , ONLY : MTAGDISTSP
      USE YOMMPI   , ONLY : MREALT

#ifdef DOC

!**** *DISSPEC0*  - SEND OR RECEIVE SPECTRAL DATA  FOR SPSP

!     Purpose.
!     --------
!           ARPEGE file.

!**   Interface.
!     ----------
!        *CALL* *DISSPEC0(.....)*

!        Explicit arguments :
!        --------------------
!           - KNUM (INPUT) : ARPEGE file number
!           - KIND (INPUT) : 0 -> SEND
!                            1 -> RECV
!           - KLEV (INPUT) : level
!           - PSPEC [INPUT (krcv=0) / OUTPUT (krcv=1)] : spectral field

!        Implicit arguments :
!        --------------------

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------
!        95-xx-xx : Original
!        Modified : 97-12-08 R. El Khatib NPRINTLEV
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


      REAL PSPEC(KSPEC2)
      REAL ZSPEC(KSPEC2)

      IF (KLEV.EQ.0) THEN
        IBSET=NBSETSP
      ELSE
        IBSET=NBSETLEV(KLEV)
        ILOCLV=KLEV-NPTRLL(NBSETLEV(KLEV))+1
      ENDIF
      IF (LDREADBL) THEN
        IPARAM=KNUM+NFLEVG*NS3D+NS2D
      ELSE
        IPARAM=KNUM
      ENDIF
      ILEVEL=KLEV

      IF (KIND.EQ.0) THEN

!     distribute field to nodes

        DO JA=1,NPROCA
          ILEN = NPOSSP(JA+1)-NPOSSP(JA)+1
          ZSPEC(1:ILEN-1)=PSPEC(NPOSSP(JA):NPOSSP(JA+1)-1)
          ZSPEC(ILEN)=PSPEC(NSPEC2G+1)
          IF ( ILEN.GT.0 ) THEN
            ISND = (IBSET-1) * NPROCA + JA
            IDEST = NPRCIDS(ISND)
            ITAG=MTAGDISTSP+(IPARAM*NFLEVG+ILEVEL)*NPROC+ISND
            IF((NPROC.GT.1).AND.(IDEST.NE.MYPROC))THEN
              CALL MPE_SEND(ZSPEC,ILEN,MREALT,IDEST,ITAG,0,0,0,IERR)
              IF (IERR.LT.0) CALL ABOR1('DISSPEC0 : ERROR IN MPE_SEND')
              IF (NPRINTLEV.EQ.2) THEN
                WRITE(NULOUT,*) 'DISSPEC0 : send spectral field',
     &        ' to ',IDEST,', tag ',ITAG,', len ',ILEN
              ENDIF
            ENDIF
          ENDIF
        ENDDO

      ELSE

!     Receive field

        IF (IBSET.EQ.MYSETB) THEN
          IF (NSPEC2.GT.0) THEN
            ISND=NASPIO(1,KNUM)
            ISEND=NPRCIDS(ISND)
            ILEN=NSPEC2+1
            ITAG=MTAGDISTSP+(IPARAM*NFLEVG+ILEVEL)*NPROC+MYPROC
            IF((NPROC.GT.1).AND.(ISEND.NE.MYPROC)) THEN
              CALL MPE_RECV(PSPEC,ILEN,MREALT,ISEND,ITAG,0,
     &                      0,0,ILENR,ISENDER,ITAGR,IERR)
              IF (IERR.LT.0) CALL ABOR1('DISSPEC0 : ERROR IN MPE_RECV')
              IF (NPRINTLEV.EQ.2) THEN
                WRITE(NULOUT,*) 'DISSPEC0 : recv spectral field',
     &        ' from ',ISENDER,' tag ',ITAGR,' len ',ILENR
              ENDIF
              IF (ILENR.NE.ILEN) THEN
                CALL ABOR1('DISSPEC0: INVALID RECEIVE MESSAGE LENGHT')
              ENDIF
            ENDIF
          ENDIF
        ENDIF

      ENDIF

      RETURN
      END SUBROUTINE DISSPEC0
