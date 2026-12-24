"""Verify a shorter certificate for the power saving in disjoint-midpoints.md."""
from math import gcd, lcm, prod

# Offsets from the equally spaced tuple in units of one integer.
S = 1 << 296
offsets = [
    0x0,
    0xa6ecc8fc1575e9af3039f73dd1f833cfbd60b0cfcf6949f6ed0000000000000,
    0xe8326c35070c019c901deaa238f6461b4aa1f919b9e2618b43f8000000000000,
    0x44c182b128ce08850063cdc24116be6b97d14d0e706b614dae5d4000000000000,
    0xa4f8946ca06f79a0d74aa224644e4ad319ae4b948a8067e929af6000000000000,
    0x544c13e748426e188efd4fa9626601ae97ac0b94a0ea9684c6635000000000000,
    0x133d2dc1a58748d928818e66f77182e591c467a4d9ca2476a2441800000000000,
    0xb088bdeb97cca809b1339655ccc4a9a05c989da0de881338f4fa1400000000000,
    0x1087fb1289ae909c9fc487657b21c8c0a6959cefdf5d9c8ff2c16e200000000000,
    0x19406f6fed8fc3847b237abf20960b4de352d4f113bec49076b332900000000000,
    0x1b05749de802fdd816afbc4bddc592c0f50322cb01cc7fb036ee1c80000000000,
    0x2925d789c74e75d5ff2e6022f9a60ac55a667911397e7d055f14c6669c0000000000,
    0x4d8bfbb0d730c13bf94aae4412a6fa9371e883090b33f5b4e0d58c6d6a0000000000,
    0x4df8e469f12af52f0e4385a95190a8b1b92123bc16e75259a338945770000000000,
    0x19e73771b3e97385f7507491fe2c37d82942ba3cb0d311feb859115d308000000000,
    0x1e0fb8ed843e93b768d9fb360604bcf09c9549514f1010d351db4a0298c000000000,
    0x90848f6c64edb0233972be931d7ffebe1366d4bc1af5c53eaf123aa9dbce000000000,
    0x8ab10b5ccab2efc9b372532978f8d41c20ed33ba5cad7bc4aa8850a79d000000000,
    0x23b3f19b62673192eb4f858268eb9159eefe2682e7d23a7d1ece2508dee7800000000,
    0x641fbeca9aa9e3485810e65f255ac4c9fdd3f21e30bf135aa9d69eb2940c00000000,
    0x2a66cb14a57d7765c0ac676830a20aa3282ab257a053e9c864f055abb5ae00000000,
    0x8afc06210dc4d8fd3ca2887e7432ab0634d8c2708f9973bd22221abbe4bb00000000,
    0xd7e3df413b643c31d340dd6ac6a52bc73762ea3de43537f06e25038045980000000,
    0x2767ecefda0902261babf2f6c8b210c28bd298acfaa8d2c76333ba0350ccc40000000,
    0x343b5e6fbef9f6b3844176c5691636b5b2d3aabdadc501e7547bd5747d9660000000,
    0x535cdffb980061c3e404dae02aad6f5fefd467e65e9b0f3b17d054fe4063a30000000,
    0xa43e9b87d7525ef5f3f693b3a4328f75282a4cf9b9f1af26bc92cfdc473db8000000,
    0x2da8b34e7d150ee89b1be830f600b349507b5aa3eefc245af53c96d977c4ac000000,
    0x15db07828de8b6fb7b0f0203808e9191b10997114c2c41b6feee0f8479713e000000,
    0x19de4c3a9896409c51c7301596d2d68d5ef2fbb12e306c3e2add2571eb9801000000,
    0x19b5cba0de9784ba243c306221c2bb90f105e0ac45d928e93ac2f16711e94ab800000,
    0x2d13de5e9a5264fe7546b370caaf55f3dcdccdc2ced424d062c51975397566c00000,
    0x646ad7f1d34812168798f09383fdc37b922bafb6de29767341ec8379e8c2ce00000,
    0xce5f9b7c787936dbd39c386f7e2a2314e8c384246842d8714a8db2e0bdf9de500000,
    0x948885ddebaa2167efea5b64759d12a93f49f8157722c9562f63dbcafce094d80000,
    0x310140c342140d01e349eb95917aec98e039428609111a4fc3fc6367bf314ad40000,
    0x2d911e1be0cb55bf02b60528325ebfff41b4c674334fe9d9eb7281235673990e0000,
    0x1fa44ea7cd3d3903a7d5d2c204d19b8aa5efac204da0eb6615edcc2691a713e50000,
    0x28a751891431ebf0abc3f8be8ed1e33a854d1a1e6e46fc2ceb6dd13281834f18000,
    0x1e60e89c2edec934a7f9c5811ae4484c1c26127c30f032551db9be250353c82ac000,
    0xad1104554182fcf13abc11908723b969aa9b68a6ee23d0f02dab5bd69e6a1dd4e000,
    0x13c6bb2c9339b69a44eb1e1f4ed8c86b141bd736f59d69a8b99c24771618c38497000,
    0x226ce0ea2a15c73e91a2b511b56623318b1b5ab347a95fac9f31413a888023629800,
    0x1b8d25157cdba6619f1e41072f9ace602e475e3a8ca9fa0226ce74abdaf9b87d0400,
    0xa837f18673f664d2b6d4261c93b1774b2a8be327b1044cf6a694670e86cb37114a00,
    0x3903293016c354e0100b8ec70c9872adf2a45c24a196cd3ffec7110a1ca1732c1f00,
    0x871f2082608eee362fcb63adf7ddceaace96492a298a2756eefe488fae938627680,
    0x6b251bc1fd4a8c169411699a4a9768bb5d5551117a08a2e8b28ef473bea50f23ec0,
    0x1df358e0691c5a6872586c3dea827865fda1bea49eac3525a4b2aa7b0543a351a6a0,
    0xaf36681b4d86d0dcff492c2810cc4f07da84e79b424fd8d9296528a572546f78590,
    0x7ad8d0a8892fc6ba7209fe0058a391478cd7a1dd5f97a242cd77d5f712371d3758,
    0x2ec4540c4e31b091524ed4cae369a48b9b8b51829890ffd8173ec745d6a11c47cdc,
    0x8de87af903ac4abbe6a033875ec44b811fba8d0a8e3d51a7a92815f02a4617963892,
    0x9cdff06f375af72eb10b2d869cebaffb097d701a2be5d281072706605a846c579f43,
]
k = 54
assert len(offsets) == k and offsets[0] == 0
assert all(0 <= x * 100000 < S for x in offsets)
h = [i * S + x for i, x in enumerate(offsets)]
small = [p for p in range(2, k + 1) if all(p % j for j in range(2, p))]
d = [lcm(*(abs(x - y) for y in h if x != y)) for x in h]
d[0] *= prod(small)


def valuation(n, p):
    v = 0
    while n % p == 0:
        v += 1
        n //= p
    return v


for p in small:
    assert valuation(d[0], p) > max(valuation(x, p) for x in d[1:])
bits = []
for j in range(k):
    for i in range(j):
        g = h[j] - h[i]
        assert gcd(d[i], d[j]) == g
        bits.append(((d[i] // g) * (d[j] // g)).bit_length())
print("gcd checks, max multiplier product bits", len(bits), max(bits))
assert len(bits) == 1431 and max(bits) == 31190

# Balanced radix 1024. Each coefficient has at most 3121 signed digits.
base = 1024
blocks = 3121
assert base ** (blocks - 1) > 3 * (1 << max(bits))
# At most two additions per block including the initial sign choices.
# Start with a positive multiple, negating the whole expression if needed.
doublings = 2 + (blocks - 1) * 10
additions = 2 * 512 + 2 * blocks
C = 3 * doublings + 2 * additions
print("entropy coefficient, denominator threshold", C, 4 * (3 + 3 * C))
assert 4 * (3 + 3 * C) < 1300000
# Exponent budget in units of 10^(-9). Include the new gap and label-counting losses.
assert 741 + 20 + 1 + 4 < 10**9 / 1300000
