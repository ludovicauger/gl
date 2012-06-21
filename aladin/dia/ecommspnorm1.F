      SUBROUTINE ECOMMSPNORM1(KFIELDSL, KFIELDSG, PMLOCAL, PMGLOBAL)

#ifdef DOC
!**** *ECOMMSPNORM1* Communicates spectral norm data for fullpos


!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *ECOMMSPNORM1(...)

!        Explicit arguments : KFIELDSL  - number of fields (input)
!        -------------------- KFIELDSG  - number of fields (input)
!                             PMLOCAL   - local m wave data   (input)
!                             PMGLOBAL  - global m wave data  (output)

!        Implicit arguments :
!        --------------------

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
!        L. Isaksen  *ECMWF*

!     Modifications.
!     --------------
!        Original: 97-08-08 
!        C.FISCHER 97-12-10: adapt commspnorm1 to aladin communications
!     ------------------------------------------------------------------
#endif


      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,NPROCB
      USE YOMDIM   , ONLY : NMSMAX   ,NSMAX    ,NUMP
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NUMPP    ,NPTRMS   ,
     &            NALLMS
      USE YOMTAG   , ONLY : MTAGSPNO
      USE YOMMPI   , ONLY : MREALT
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL (L)

      REAL PMLOCAL(KFIELDSL,NUMP), PMGLOBAL(KFIELDSG,0:NMSMAX)

      REAL ZSENDBUF(KFIELDSL*NUMP), ZRECVBUF(KFIELDSG*(NMSMAX+1))
      DATA IADDTAG/0/

      IBUFLENS=SIZE(ZSENDBUF)
      IBUFLENR=SIZE(ZRECVBUF)

      IOMASTER=MIN(NPROC,1)
      ITAG = MTAGSPNO+IADDTAG
      IADDTAG=MOD(IADDTAG+1,100)

! ------------------------------------------------------------------

!     2.    Send local data to the IOMASTER PE
!           ----------------------------------

      ISTOTAL = SIZE(PMLOCAL) 

      ZSENDBUF(1:ISTOTAL) = RESHAPE(PMLOCAL,SHAPE(ZSENDBUF(1:ISTOTAL)))

      IF (ISTOTAL.GT.IBUFLENS) CALL ABOR1(' ECOMMSPNORM1 : SEND BUFFER '
     &    // 'TOO SMALL ')
      IF (NPROC.GT.1.AND.MYPROC.NE.IOMASTER) THEN
        CALL MPE_SEND(ZSENDBUF,ISTOTAL,MREALT,NPRCIDS(IOMASTER),ITAG,0,
     &                0,0,IERR)
        IF (IERR.LT.0) CALL ABOR1(' ECOMMSPNORM1 : ERROR IN MPE_SEND')
      ENDIF

! ------------------------------------------------------------------

!     3.    Receive and store data in global version. Local data 
!           is treated as if it was received from another PE
!           ------------------------------------------------

      IF (MYPROC.EQ.IOMASTER) THEN
        DO JROF=1,NPROC
          IF (JROF.EQ.IOMASTER) THEN
            ZRECVBUF(1:ISTOTAL)=ZSENDBUF(1:ISTOTAL)
            IRECVID=MYPROC
            IMSGLEN=ISTOTAL
          ELSE
            CALL MPE_RECV(ZRECVBUF,IBUFLENR,MREALT,-1,ITAG,0,0,0,
     &        IMSGLEN,IRECVID,ITAGR,IERR)
            IF (IERR.LT.0) 
     &         CALL ABOR1(' ECOMMSPNORM1 : ERROR IN MPE_RECV')
          ENDIF

          IRECVSETA=MOD(IRECVID-1,NPROCA)+1
          IRECVSETB=(IRECVID-1)/NPROCA+1
          IRECVNUMP=NUMPP(IRECVSETA)
          IF (IRECVSETB.GT.1) 
     &       CALL ABOR1(' ECOMMSPNORM1 : NPROCB>1 NOT ' 
     &      // ' IMPLEMENTED' )
!C        IRECVLEV=NUMLL(IRECVSETB)
          IRECVLEV=KFIELDSL
!C        ISTLEV=NPTRLL(IRECVSETB)
          ISTLEV=1

!CLI In the line below we should really use KFIELDSL from the RECV

          ITOTAL=KFIELDSL*IRECVNUMP
          IF (IMSGLEN.NE.ITOTAL) THEN
            WRITE(NULOUT,*) ' ECOMMSPNORM1 : IMSGLEN, IEXPECTED',
     &         IMSGLEN,ITOTAL
            CALL ABOR1('ECOMMSPNORM1 : '//
     &         ' RECEIVED MESSAGE LENGTH OF WRONG SIZE')
          ENDIF

          DO JMLOC=1,IRECVNUMP
            IM=NALLMS(NPTRMS(IRECVSETA)-1+JMLOC)
            DO JL=1,IRECVLEV
              ILEV=ISTLEV+JL-1
              PMGLOBAL(ILEV,IM)=ZRECVBUF((JMLOC-1)*IRECVLEV+JL)
            ENDDO
          ENDDO
        ENDDO
      ENDIF

      RETURN
      END SUBROUTINE ECOMMSPNORM1
