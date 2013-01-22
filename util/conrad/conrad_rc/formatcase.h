// Add following 6 lines for your format replacing SIMPLEF with your format's name used in format/Read(your format name).cpp.h file and SimpleFormat with your format's name.
#ifdef FORMAT_SIMPLEF
        case SIMPLEF:
            if ( iret = ReadingSimpleFormatData( args,  argv, vs_uc))
            return(iret);
            break;
#endif
#ifdef FORMAT_IRISRAW
        case IRISRAW:
            if ( iret = ReadingIRISRAWData( args,  argv, vs_uc))
            return(iret);
            break;
#endif
#ifdef FORMAT_ZAMG
        case ZAMG: 
            if ( iret = ReadingiZAMGData( args,  argv, vs_uc))
            return(iret);
            break
#endif
