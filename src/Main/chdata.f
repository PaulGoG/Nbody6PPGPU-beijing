      SUBROUTINE CHDATA(XJ,VJ,BODYJ)
*
*
*       Basic data for chain members.
*       -----------------------------
*
      INCLUDE 'common6.h'
      PARAMETER  (NMX=10,NMX3=3*NMX,NMXm=NMX*(NMX-1)/2)
      REAL*8  M,MASS,MC,MIJ,MKK
      COMMON/CHAIN1/  XCH(NMX3),VCH(NMX3),M(NMX),
     &                ZZ(NMX3),WC(NMX3),MC(NMX),
     &                XI(NMX3),PI(NMX3),MASS,RINV(NMXm),RSUM,MKK(NMX),
     &                MIJ(NMX,NMX),TKK(NMX),TK1(NMX),INAME(NMX),NN
      COMMON/CHAINC/  XC(3,NCMAX),UC(3,NCMAX),BODYC(NCMAX),ICH,
     &                LISTC(LMAX)
      COMMON/CHREG/  TIMEC,TMAX,RMAXC,CM(10),NAMEC(6),NSTEP1,KZ27,KZ30
      REAL*4  XJ(3,6),VJ(3,6),BODYJ(6)
*
*
*       Save global address of all chain members in common array JLIST.
*       A member is the body of its name NAMEC, a single body or the c.m.
*       of a dormant pair; the member whose name no body carries is the
*       reference body, the one body of NAME = 0 (its name is in NAME0).
*       The reference body is searched by that name and not taken from
*       ICH, which is current only after a call of CHFIND.
      IREF = 0
      NZ = 0
      DO 3 J = IFIRST,NTOT
          IF (NAME(J).EQ.0) THEN
              IREF = J
              NZ = NZ + 1
          END IF
    3 CONTINUE
      IF ((IREF.NE.ICH.OR.NZ.NE.1).AND.rank.EQ.0) THEN
          WRITE (6,4)  TIME+TOFF, ICH, IREF, NZ, N, NTOT
    4     FORMAT (' WARNING!   CHDATA   STALE ICH   T ICH IREF NZ N',
     &            ' NTOT ',F12.5,5I9)
      END IF
*       Without a body of NAME = 0 no member can be placed: zero addresses
*       (OUTPUT skips them) and no coordinates.
      IF (NZ.EQ.0) THEN
          DO 6 L = 1,NCH
              JLIST(L) = 0
              BODYJ(L) = 0.0
    6     CONTINUE
          RETURN
      END IF
      DO 2 L = 1,NCH
          JLIST(L) = IREF
          DO 1 J = IFIRST,NTOT
              IF (NAME(J).EQ.NAMEC(L)) JLIST(L) = J
    1     CONTINUE
    2 CONTINUE
*
*       Obtain global coordinates & velocities from current chain & c.m.
      LK = 0
      DO 10 I = 1,NCH
          BODYJ(I) = BODYC(I)
          DO 5 K = 1,3
              LK = LK + 1
              XJ(K,I) = XCH(LK) + X(K,IREF)
              VJ(K,I) = VCH(LK) + XDOT(K,IREF)
    5     CONTINUE
   10 CONTINUE
*
      RETURN
*
      END
