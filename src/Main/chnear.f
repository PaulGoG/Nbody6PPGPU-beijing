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
*       RN is a lower limit of the distance of a member until the end of the
*       block. XC and UC are set at its beginning (TPREV), and the pairs are
*       advanced to its end (TBLOCK) before the chain: the pair at its place
*       at TIME is compared with the whole straight path of every member in
*       the block, less the way of the pair from TIME to the end. (After an
*       adjustment within the block, and after REDUCE with TIME < TPREV, XC
*       can be set at another time: the path then misses at most the way of
*       the member in the difference.)
*
*       VN is the speed a member can have against the pair: the largest one
*       at present, and not less than the speed of the lightest member
*       that takes the whole energy of the chain (a slingshot raises the
*       speed by a large factor within an unperturbed interval).
*
      INCLUDE 'common6.h'
      COMMON/CHAINC/  XC(3,NCMAX),UC(3,NCMAX),BODYC(NCMAX),ICH,
     &                LISTC(LMAX)
      COMMON/ECHAIN/  ECH
*
*
      DTB = MAX(TBLOCK - TPREV,0.0D0)
      R2 = 1.0D+20
      V2 = 0.0D0
      BMIN = BODY(JCH)
      DO 10 L = 1,NCH
          A1 = XC(1,L) - X(1,I)
          A2 = XC(2,L) - X(2,I)
          A3 = XC(3,L) - X(3,I)
          V2 = MAX(V2,(UC(1,L) - XDOT(1,I))**2 +
     &                (UC(2,L) - XDOT(2,I))**2 +
     &                (UC(3,L) - XDOT(3,I))**2)
*       Time of the closest approach on the path (0 if receding).
          RV = A1*UC(1,L) + A2*UC(2,L) + A3*UC(3,L)
          S = 0.0D0
          IF (RV.LT.0.0D0) S = MIN(DTB,-RV/
     &                 (UC(1,L)**2 + UC(2,L)**2 + UC(3,L)**2))
          R2 = MIN(R2,(A1 + UC(1,L)*S)**2 + (A2 + UC(2,L)*S)**2 +
     &                                      (A3 + UC(3,L)*S)**2)
          IF (BODYC(L).GT.0.0D0) BMIN = MIN(BMIN,BODYC(L))
   10 CONTINUE
      VI = SQRT(XDOT(1,I)**2 + XDOT(2,I)**2 + XDOT(3,I)**2)
      RN = MAX(SQRT(R2) - VI*MAX(TBLOCK - TIME,0.0D0),0.0D0)
      VCM2 = (XDOT(1,JCH) - XDOT(1,I))**2 +
     &       (XDOT(2,JCH) - XDOT(2,I))**2 + (XDOT(3,JCH) - XDOT(3,I))**2
      VN = MAX(SQRT(V2),SQRT(VCM2) + SQRT(2.0*ABS(ECH)/BMIN))
*
      RETURN
*
      END
