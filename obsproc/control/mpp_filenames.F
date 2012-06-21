      SUBROUTINE MPP_filenames(KOFFSET)
      USE PARIOD   , ONLY : JPMXCMAF ,JPMXBUFF ,JPMXBF6H
      USE YOMCIOD  , ONLY : CCONVIO  ,CTOVSIO  ,CATOVIO  ,CSCATIO  ,
     &            CSSMIIO  ,CGEOSIO  ,CA1BUIO  ,CA2BUIO  ,CSIMUIO  ,
     &            COCMAIO  ,CCMAIO   ,CACMAO   ,CFBBOI   ,CTEMPBF  ,
     &            CBUGDE   ,CBUGEN   ,CBUGRE   ,CSCATAB  ,CSPECIO
      USE YOMMPP   , ONLY : MYPROC   ,NPROC
      USE YOMMPP   , ONLY : MYPROC   ,NPROC
      USE strhandler ,only: expand_string

      implicit none
      integer, intent(in)       :: KOFFSET ! Offset to ID
! === END OF INTERFACE BLOCK ===

      integer j, ID_myproc, ID_nproc
      character(len=14) cl_tmp(1)

      ID_myproc = myproc + KOFFSET
      ID_nproc  = nproc  + KOFFSET

      do j=1,JPMXBF6H
        CCONVIO(j) = trim(adjustl(CCONVIO(j)))//'.%p'
      enddo
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CCONVIO(1:JPMXBF6H))

      do j=1,JPMXBF6H
        CTOVSIO(j) = trim(adjustl(CTOVSIO(j)))//'.%p'
      enddo
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CTOVSIO(1:JPMXBF6H))

      do j=1,JPMXBF6H
        CATOVIO(j) = trim(adjustl(CATOVIO(j)))//'.%p'
      enddo
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CATOVIO(1:JPMXBF6H))

      do j=1,JPMXBF6H
        CSCATIO(j) = trim(adjustl(CSCATIO(j)))//'.%p'
      enddo
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CSCATIO(1:JPMXBF6H))

      do j=1,JPMXBF6H
        CSSMIIO(j) = trim(adjustl(CSSMIIO(j)))//'.%p'
      enddo
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CSSMIIO(1:JPMXBF6H))

      do j=1,JPMXBF6H
        CGEOSIO(j) = trim(adjustl(CGEOSIO(j)))//'.%p'
      enddo
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CGEOSIO(1:JPMXBF6H))

      do j=1,JPMXBF6H
        CA1BUIO(j) = trim(adjustl(CA1BUIO(j)))//'.%p'
      enddo
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CA1BUIO(1:JPMXBF6H))

      do j=1,JPMXBF6H
        CA2BUIO(j) = trim(adjustl(CA2BUIO(j)))//'.%p'
      enddo
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CA2BUIO(1:JPMXBF6H))

      do j=1,JPMXBF6H
        CSIMUIO(j) = trim(adjustl(CSIMUIO(j)))//'.%p'
      enddo
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CSIMUIO(1:JPMXBF6H))

      do j=1,JPMXBF6H
        COCMAIO(j) = trim(adjustl(COCMAIO(j)))//'.%p'
      enddo
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, COCMAIO(1:JPMXBF6H))

      do j=1,JPMXCMAF
        CCMAIO(j) = trim(adjustl(CCMAIO(j)))//'.%p'
      enddo
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CCMAIO(1:JPMXCMAF))

      do j=1,JPMXCMAF
        CACMAO(j) = trim(adjustl(CACMAO(j)))//'.%p'
      enddo
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CACMAO(1:JPMXCMAF))

      do j=1,JPMXBUFF
        CFBBOI(j) = trim(adjustl(CFBBOI(j)))//'.%p'
      enddo
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CFBBOI(1:JPMXBUFF))

      do j=1,JPMXBUFF
        CTEMPBF(j) = trim(adjustl(CTEMPBF(j)))//'.%p'
      enddo
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, CTEMPBF(1:JPMXBUFF))

      CBUGDE = trim(adjustl(CBUGDE))//'.%p'
      cl_tmp(1) = CBUGDE
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, cl_tmp)
      CBUGDE = cl_tmp(1)

      CBUGEN = trim(adjustl(CBUGEN))//'.%p'
      cl_tmp(1) = CBUGEN
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, cl_tmp)
      CBUGEN = cl_tmp(1)

      CBUGRE = trim(adjustl(CBUGRE))//'.%p'
      cl_tmp(1) = CBUGRE
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, cl_tmp)
      CBUGRE = cl_tmp(1)

      CSCATAB = trim(adjustl(CSCATAB))//'.%p'
      cl_tmp(1) = CSCATAB
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, cl_tmp)
      CSCATAB = cl_tmp(1)

      CSPECIO = trim(adjustl(CSPECIO))//'.%p'
      cl_tmp(1) = CSPECIO
      CALL expand_string(ID_myproc, ID_nproc,
     &     1, 1, cl_tmp)
      CSPECIO = cl_tmp(1)

      END SUBROUTINE MPP_filenames
