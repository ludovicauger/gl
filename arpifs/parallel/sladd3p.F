      SUBROUTINE SLADD3P(KFLDSLB,PB1,PB1A)


      USE YOMGEM   , ONLY : NGPTOT
      USE YOMDIM   , ONLY : NPROMA
      USE YOMMP    , ONLY : NSLCORE  ,NASLB1

      IMPLICIT LOGICAL (L)

      REAL PB1(NPROMA,KFLDSLB,(NGPTOT-1)/NPROMA+1)
      REAL PB1A(NASLB1,KFLDSLB,1)

      ZHUGE=HUGE(ZZZ)

      DO JFLD=1,KFLDSLB
        DO JROF=1,NASLB1
          PB1A(JROF,JFLD,1)=ZHUGE
        ENDDO
      ENDDO
!*    1.      Copy and reorganize PB1 from NPROMA blocked form to NASLB1 form.
!             Add space for 3 extra points for each full latitude.
!             New structure is stored in PB1A

      DO JNUM=1,NGPTOT,NPROMA
        IBLOCK=(JNUM-1)/NPROMA+1
        DO JFLD=1,KFLDSLB
          DO JROF=JNUM,MIN(JNUM-1+NPROMA,NGPTOT)
            PB1A(NSLCORE(JROF),JFLD,1)=PB1(JROF-JNUM+1,JFLD,IBLOCK)
          ENDDO
        ENDDO
      ENDDO

!  PB1 Can be deallocated now !!

      RETURN
      END SUBROUTINE SLADD3P
