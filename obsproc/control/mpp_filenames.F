#ifdef PARAL
      SUBROUTINE MPP_filenames(KOFFSET)
!--      integer, intent(in)       :: KOFFSET ! Offset to ID
! === END OF INTERFACE BLOCK ===

      USE PARIOD   , ONLY : JPMXCMAF ,JPMXBUFF ,JPMXBF6H
      USE YOMCIOD  , ONLY : CCONVIO  ,CTOVSIO  ,CSCATIO  ,CSSMIIO  ,
     &            CA1BUIO  ,CA2BUIO  ,CSIMUIO  ,COCMAIO  ,CCMAIO   ,
     &            CACMAO   ,CFBBOI   ,CTEMPBF  ,CBUGDE   ,CBUGEN   ,
     &            CBUGRE   ,CSCATAB  ,CSPECIO
      USE YOMMPP   , ONLY : MYPROC   ,NPROC    ,MYPROC   ,NPROC

#include "implic.h"

      integer ID_myproc, ID_nproc

      ID_myproc = myproc + KOFFSET
      ID_nproc  = nproc  + KOFFSET

!      write(6,*)'MPP_filenames: CCONVVIO before expansion'
!      do j=1,JPMXBF6H
!         write(6,*) j,'"'//CCONVIO(j)//'"'
!      enddo
!      call flush(6)

      do j=1,JPMXBF6H
        CCONVIO(j) = trim(adjustl(CCONVIO(j)))//'.%p'
      enddo
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CCONVIO, JPMXBF6H)

!      write(6,*)'MPP_filenames: CCONVVIO after expansion'
!      do j=1,JPMXBF6H
!         write(6,*) j,'"'//CCONVIO(j)//'"'
!      enddo
!      call flush(6)

      do j=1,JPMXBF6H
        CTOVSIO(j) = trim(adjustl(CTOVSIO(j)))//'.%p'
      enddo
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CTOVSIO, JPMXBF6H)

      do j=1,JPMXBF6H
        CSCATIO(j) = trim(adjustl(CSCATIO(j)))//'.%p'
      enddo
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CSCATIO, JPMXBF6H)

      do j=1,JPMXBF6H
        CSSMIIO(j) = trim(adjustl(CSSMIIO(j)))//'.%p'
      enddo
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CSSMIIO, JPMXBF6H)

      do j=1,JPMXBF6H
        CA1BUIO(j) = trim(adjustl(CA1BUIO(j)))//'.%p'
      enddo
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CA1BUIO, JPMXBF6H)

      do j=1,JPMXBF6H
        CA2BUIO(j) = trim(adjustl(CA2BUIO(j)))//'.%p'
      enddo
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CA2BUIO, JPMXBF6H)

      do j=1,JPMXBF6H
        CSIMUIO(j) = trim(adjustl(CSIMUIO(j)))//'.%p'
      enddo
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CSIMUIO, JPMXBF6H)

      do j=1,JPMXBF6H
        COCMAIO(j) = trim(adjustl(COCMAIO(j)))//'.%p'
      enddo
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, COCMAIO, JPMXBF6H)

      do j=1,JPMXCMAF
        CCMAIO(j) = trim(adjustl(CCMAIO(j)))//'.%p'
      enddo
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CCMAIO, JPMXCMAF)

      do j=1,JPMXCMAF
        CACMAO(j) = trim(adjustl(CACMAO(j)))//'.%p'
      enddo
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CACMAO, JPMXCMAF)

      do j=1,JPMXBUFF
        CFBBOI(j) = trim(adjustl(CFBBOI(j)))//'.%p'
      enddo
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CFBBOI, JPMXBUFF)

      do j=1,JPMXBUFF
        CTEMPBF(j) = trim(adjustl(CTEMPBF(j)))//'.%p'
      enddo
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CTEMPBF, JPMXBUFF)

      CBUGDE = trim(adjustl(CBUGDE))//'.%p'
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CBUGDE, 1)

      CBUGEN = trim(adjustl(CBUGEN))//'.%p'
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CBUGEN, 1)

      CBUGRE = trim(adjustl(CBUGRE))//'.%p'
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CBUGRE, 1)

      CSCATAB = trim(adjustl(CSCATAB))//'.%p'
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CSCATAB, 1)

      CSPECIO = trim(adjustl(CSPECIO))//'.%p'
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CSPECIO, 1)

      END SUBROUTINE MPP_filenames
#else
      SUBROUTINE dummy_MPP_filenames()
      USE PARIOD
      USE YOMCIOD
      USE YOMMPP
      RETURN
      END SUBROUTINE dummy_MPP_filenames
#endif
