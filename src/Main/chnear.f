      SUBROUTINE CHNEAR(I,JCH,RN,VN)
*
*
*       Distance and speed of chain members near a pair.
*       ------------------------------------------------
*
*       For the perturbation tests of the KS pair with c.m. #I (KSLIST and
*       TPERT), which a member can reach while the c.m. #JCH of the chain
*       stays away. (The index comes from the caller: ICH is not current
*       while KSREG moves the bodies.)
*
*       VN is the speed a member can have against the pair: the largest one
*       at present, and not less than the speed of the lightest member
*       that takes the whole energy of the chain (a slingshot raises the
*       speed by a large factor within a fraction of the interval).
*
*       RN is the distance of the nearest member less the way at the speed
*       VN during the time that the coordinates can be off: XC is set at
*       the beginning of the block (TPREV) and used by the pairs up to its
*       end (TBLOCK), and the chain can be ahead of both (TS).
*
      INCLUDE 'common6.h'
      COMMON/CHAINC/  XC(3,NCMAX),UC(3,NCMAX),BODYC(NCMAX),ICH,
     &                LISTC(LMAX)
      COMMON/CLUMP/   BODYS(NCMAX,5),T0S(5),TS(5),STEPS(5),RMAXS(5),
     &                NAMES(NCMAX,5),ISYS(5)
      COMMON/ECHAIN/  ECH
*
*
      R2 = 1.0D+20
      V2 = 0.0D0
      BMIN = BODY(JCH)
      DO 10 L = 1,NCH
          R2 = MIN(R2,(XC(1,L) - X(1,I))**2 + (XC(2,L) - X(2,I))**2 +
     &                                        (XC(3,L) - X(3,I))**2)
          V2 = MAX(V2,(UC(1,L) - XDOT(1,I))**2 +
     &                (UC(2,L) - XDOT(2,I))**2 +
     &                (UC(3,L) - XDOT(3,I))**2)
          IF (BODYC(L).GT.0.0D0) BMIN = MIN(BMIN,BODYC(L))
   10 CONTINUE
      VCM2 = (XDOT(1,JCH) - XDOT(1,I))**2 +
     &       (XDOT(2,JCH) - XDOT(2,I))**2 + (XDOT(3,JCH) - XDOT(3,I))**2
      VN = MAX(SQRT(V2),SQRT(VCM2) + SQRT(2.0*ABS(ECH)/BMIN))
*
      DTX = TBLOCK - TPREV
      DO 20 L = 1,NSUB
          IF (ISYS(L).EQ.3) DTX = MAX(DTX,TS(L) - TPREV)
   20 CONTINUE
      RN = MAX(SQRT(R2) - VN*MAX(DTX,0.0D0),0.0D0)
*
      RETURN
*
      END
