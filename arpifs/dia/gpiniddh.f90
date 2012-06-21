      SUBROUTINE GPINIDDH(KGL1,KGL2,KST,KEND
     &                   ,KDDHI,PDHSF,PDHCV,PNEB,PCLCT
     &                   ,KVDHGO,KVDHJ,kstglo)
!****
!     ------------------------------------------------------------------

!     INITIALIZING THE LOCATION & WEIGHT VECTORS.
!     DIAGNOSTICS PAR DOMAINES HORIZONTAUX
!     ------------------------------------

!       -------------------------------------------------------
!     GOAL
!     ----

!     INPUT PARAMETERS
!     ----------------

!     ARGUMENTS IMPLICITES
!     --------------------

!     AUTRES ENTREES
!     --------------

!     OUTPUT
!     ------

!     WRITTEN BY
!     ----------

!     MODIFIED
!     --------
!     98-01-02 J.M. Piriou: pole points weights are initialized to a zero value.
!     Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!      - modification of a comment.


!     ------------------------------------------------------------------
!     IDDHI(NPROMA) : DISTRIBUTION OF INTERNAL AREAS INDEXES
!     PDHSF(NPROMA) : DISTRIBUTION OF HORIZONTAL MEANS WEIGHTS
!     PDHCV(NPROMA,0:NFLEVG,NDHCVSU): VERTICAL FIELDS FOR ACCUMULATION

      USE YOMDIM   , ONLY : NDGL     ,NDGUN    ,NDGUX    ,NDLUN    ,
     &            NDLUX    ,NFLEVG   ,NPROMA
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP
      USE YOMSC2   , ONLY : NSTABUF
      USE YOMCT0   , ONLY : LMESSP
      USE YOMLDDH  , ONLY : LHDVRF
      USE YOMMDDH  , ONLY : NDHCVSUN ,NVDHLO   ,NVDHGL   ,NDDHI    ,HDSF

      IMPLICIT LOGICAL (L)

!     Diagnostics DDH
!     ---------------

      INTEGER KDDHI(NPROMA)
      REAL PDHSF(NPROMA)
      REAL PDHCV(NPROMA,0:NFLEVG,NDHCVSUN)
      REAL PNEB   (NPROMA,NFLEVG)
      REAL PCLCT (NPROMA)

      IF (LMESSP) THEN
        DO JROF=KST,KEND
          KDDHI(JROF)=NDDHI(JROF+KSTGLO-1)
          PDHSF(JROF)=HDSF(JROF+KSTGLO-1)
        ENDDO

      ELSE
        IROF=NSTABUF(KGL1)-1
        DO JGL=KGL1,KGL2
          DO JLON=0,NLOEN(JGL)+2
!
!           Compute IBIN: 1 if inside significant part
!           of gaussian grid, 0 if ALADIN extension areas.
!
!           Longitude part of IBIN.
!
            IBIN=MAX(0,SIGN(1,JGL-NDGUN))
            IBIN=MIN(IBIN,MAX(0,SIGN(1,NDGUX-JGL)))
            IBIN=MIN(IBIN,MAX(0,SIGN(1,JGL-1)))
            IBIN=MIN(IBIN,MAX(0,SIGN(1,NDGL-JGL)))
!
!           Latitude part of IBIN.
!
            IBIN=MIN(IBIN,MAX(0,SIGN(1,JLON-NDLUN)))
            IBIN=MIN(IBIN,MAX(0,SIGN(1,NLOEN(JGL)-JLON)))
            IBIN=MIN(IBIN,MAX(0,SIGN(1,NDLUX-JLON)))
!
!           Initialize location & weight vectors.
!
            ILON=MAX(1,MIN(NLOEN(JGL),JLON))
            IGL=MAX(1,MIN(NDGL,JGL))
            IROF=IROF+1
            KDDHI(IROF)=NDDHI(ILON+NSTAGP(IGL))
            PDHSF(IROF)=REAL(IBIN)*HDSF(ILON+NSTAGP(IGL))
          ENDDO
        ENDDO
      ENDIF


!        INITIALISATION OF INTERMEDIATE COMPUTATION ARRAYS
!        IN ORDER TO MAKE THE ACCUMULATION EASIER

      DO JSU=1,NDHCVSUN
        DO JROF=KST,KEND
          PDHCV(JROF,0   ,JSU)=0.
        ENDDO
      ENDDO  

      DO  JLEV=1,NFLEVG
        DO JROF=KST,KEND
          PNEB(JROF,JLEV)=0.
        ENDDO
      ENDDO  

      DO JROF=KST,KEND
        PCLCT(JROF)=0.
      ENDDO  

!        INITIALISATION IN CASE OF CONTROL OPTION

      KVDHGO=0
      KVDHJ=1
      IF (LHDVRF) THEN
        IF (NVDHGL.GE.KGL1.AND.NVDHGL.LE.KGL2) THEN
          KVDHGO=1
          KVDHJ=NSTABUF(NVDHGL)+NVDHLO
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE GPINIDDH
       
