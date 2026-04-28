
from field.fr import Fr
from curve.g1 import G1
from hashlib import sha3_256

class Transcript:
    def __init__(self, label: bytes = b"plonk"):
        self._state = label
    
    def append(self, label: str, data: G1 | Fr): 
        self._state += label.encode() + str(data).encode()
    
    def challenge(self, label: str) -> Fr:
        hash_bytes = sha3_256(self._state + label.encode()).digest()
        challenge_value = int.from_bytes(hash_bytes, 'big')
        return Fr(challenge_value)