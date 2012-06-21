#ifdef FUJITSU
      subroutine flintstones()
      end
#else
      subroutine mpe_broadcast()
      print *,'*** Error in MPE_BROADCAST ***'
      print *,'This routine should not have been called'
      stop '*ERROR*'
      end

      subroutine mpei_abort()
      print *,'*** Error in MPEI_ABORT ***'
      print *,'This routine should not have been called'
      stop '*ERROR*'
      end

      subroutine mpe_myrank()
      print *,'*** Error in MPE_MYRANK ***'
      print *,'This routine should not have been called'
      stop '*ERROR*'
      end

      subroutine mpe_nproc()
      print *,'*** Error in MPE_NPROC ***'
      print *,'This routine should not have been called'
      stop '*ERROR*'
      end

      subroutine util_filesize()
      print *,'*** Error in UTIL_FILESIZE ***'
      print *,'This routine should not have been called'
      stop '*ERROR*'
      end

      subroutine util_readraw()
      print *,'*** Error in UTIL_READRAW ***'
      print *,'This routine should not have been called'
      stop '*ERROR*'
      end

      subroutine util_writeraw()
      print *,'*** Error in UTIL_WRITERAW ***'
      print *,'This routine should not have been called'
      stop '*ERROR*'
      end

      subroutine util_remove_file()
      print *,'*** Error in UTIL_REMOVE_FILE ***'
      print *,'This routine should not have been called'
      stop '*ERROR*'
      end
#endif
