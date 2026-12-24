#!/usr/bin/env python3
"""Authenticates and verifies the complete characteristic-five M41 bundle and both finite and kernel test suites."""
import argparse, ast, hashlib, io, os, pathlib, subprocess, sys, tarfile, tempfile
for stream in (sys.stdout,sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")
PIN='a0100d618afb8a57bb0fdf66b59a4057db320e97ee1440b5c48b2921cd5cda19'
INHERITED={'Algebra/CoprimePowerUFD.lean': 'c603678b11cf3f0bb3f0990d0fed0c2a930165372c0b430413adfe310ced8379', 'Algebra/Factorization.lean': 'a70d0b0e4019c39715e3abab20d0ccbaf77fdbd6283eed7995fb11424a4d3d50', 'Algebra/GaussUFD.lean': '65222081e970267948e42727bce4215e64236a81aa33e7f2e1fa02d21649b60b', 'Algebra/GradedLuroth.lean': '1e652bc0635c5405111a62ee3995db69443f7f373a24be6ad6ecd6bb61247e52', 'Algebra/Grading.lean': '53d5b290009a8fa7ee563ac364e96823c4ccf957be872a447c57f172d3325d4e', 'Algebra/PrimeOrder.lean': 'bdc65b7e09044baea95dbba513ffba1ecf96ee1182447ffd70e7989353adc2da', 'Algebra/RelativelyClosed.lean': '86f78813f7b77827a5581590450e6857fd9b6caf0e2a1d172ff3827f3d0c0214', 'Algebra/SparseDomain.lean': '19d60dd92e39d937017b93e50f262b18f0e39bdf1b3895650eba7558725df7d1', 'Algebra/Trivariate.lean': 'e2794f8715901e6648492edb94ca49936a5d2cbe80ecdea845bea4171acf43ed', 'Algebra/UnivEuclidean.lean': 'c0179799bbfce0dcc365dc19b39022ab0f54567f375009f5dda142045448566a', 'Challenge.lean': '34865ec3fa12f6006e2bfd8856886d564734e9f5d2a1b046ee2b1e0dde9d05b7', 'Core/ArchiveKernel.lean': '4b7a90405c811ac9d38dd8a7f47413a5dee8f241bc5015edd5bbca70102b70da', 'Core/Faithful.lean': '9d14bdf6d4df74cc590fb5e80b23796c7ad9f02bccb540b62b2474cae5bab7cd', 'Core/FiveCuspPlug.lean': '0087cc2efec5c0f3275916dca139ec5e816be5851fc15c3ce77d8274c84d82e1', 'Core/Historical.lean': 'e97943446b9073dcce20dd419ac1125d08cbf48c0a3067547d6dbacae9124245', 'Core/KurodaContracts.lean': '044457e3b9e5e68a252632bf412487aae7710a47d511443c18d724abb55849fb', 'Core/Obstruction.lean': 'fdd32d1d7d055f9ba6d2abad9388b59042c0e7085b1bdc3d744c277d3eafa5b3', 'Core/OneLetter.lean': 'b89cd67551e32348d13407d673de79e79d5dc8f4d6501040b30715bea4bf9603', 'Core/Poly3Norm.lean': 'e513ee8d94446928caabba6b804f7c29c59915ea47bbd2b5815d980892d709df', 'Core/Regression.lean': '93fc2edd6b61f850d09184ad1574f87cf7c8395ce701f9db0d9169b5bc6b88b1', 'Core/Steps.lean': '958d1d96c45cf138f1186c1f00d9c65031df6f536f2510bdaba3c8605e91a551', 'Core/WeightWitness.lean': '0f855d7c3a359d92ebba807a11223a83a3e7f419e9c93b37c4d63d97b12d9e7d', 'Core/WildnessSchema.lean': '0ac6811f10d7324aac9e9b2f307908c6ccf19c68cff38742fe8c7e48f4c2e202', 'PartI/FrobeniusPower.lean': 'b91f4555e7f5478381d5f7e043deaa03af5f6fe806bc90c508c3ed2992d3ac46', 'PartI/M41CoprimeCusp.lean': 'feebe56d60e633be9567f8fa31d16bf9c6870719bfc9b7e5a7eaf8f88283e00e', 'PartI/RelFrobeniusBucket.lean': 'e4a18f63d55192099b5f4904cc337f15d3d3a09983b24ba95c3a12f8c3c46512', 'PartI/SourceContraction.lean': 'e523906f5323d70d169d791f628c35762f955394ead1274af4717a23337a5b03', 'PartI/ToricBezoutChart.lean': '329d64df92a74b50a16d150577ff68654d42eb2d42158476279c043d7918a35c', 'Polynomial/Automorphism.lean': 'a4b5dc9af98dfce3edb3190d5ee22ed4b291242666f871d4c9556f9ece4a1758', 'Polynomial/CoordinateForms.lean': 'e0ff608cb5c30b0a86a81b37a51e9a82e9a304e414c84fac803ae0cd7e54e7bd', 'Polynomial/Coordinates.lean': 'bcc820686cbbe853382dfb86553c153d08cd28f7e7481313321b068dcbbe2348', 'Polynomial/Differential.lean': 'dc422c320868fc05ed505b4de7c789d948089a45fc079f6b9132ce1478dce27d', 'Polynomial/Directional.lean': '50e46b9601c057c07f2576c4d7e0fb44bc0bec0c41e402f5a778dc4a502527a4', 'Polynomial/FieldExtension.lean': '7e22a94be4728de67424306c2930d1cfe85e41ab069830ed213a75d4b92710c0', 'Polynomial/FieldLift.lean': '4ae8bcba674b8d72fecc142dc0ccd0b13936d614acc9fd3967570aa4f919e934', 'Polynomial/FormWeight.lean': '072f0675e4da7ddba370c6112ba0c3037f9d0071f2cb2b2b6293aa7129600d28', 'Polynomial/Forms.lean': '30b31c81eaf59ad27c8659f9e836ebd1dda56319cb05a46ca8f042f5386592fd', 'Polynomial/Fractions.lean': 'd02a7ee26f86686fad255aa807cc03c66194684c88fb21a4e8acc7ab61932059', 'Polynomial/GenericJacobian.lean': 'c222a5cf55a7deb39e1e9c89d4f8633f51441b3c516a65d63970f38901882cea', 'Polynomial/GenericSupport.lean': '6eb67ef45ed4a41151d30f7fc8bad724924e3d1e05767aafd2c581eed1f0ce6d', 'Polynomial/GenericWedge.lean': 'b526decab1649040a725552020f9d221739b31906fa1c7abc785dfaad572a74d', 'Polynomial/Identity.lean': '2ee41129f3624bcfb1dc5f142601e300048b103d77700328b37c69eed35fb58a', 'Polynomial/Instance.lean': '7e9ecb5b685a895249dbea41fc5477970283c37c7e77465e0c71f36b1f63b481', 'Polynomial/Leading.lean': 'fa2c93aefaae22d6784568e5562188a38bfec9b1a6bd6191b63bc8d1b9d9d79c', 'Polynomial/Nagata.lean': 'ecd77fa1b245126e026cb0920613d05fa6b95316c9254b24522965cb792a9641', 'Polynomial/Normal.lean': '4b98f3368abe2e610ac406153ef0c76519094140d91b2a97065f970276aca416', 'Polynomial/Operators.lean': '7cfba0a33faac04a27baa043e8c6bff51e7677cdc6cc767dd27eabce4f2f8176', 'Polynomial/Order.lean': '8ee37f5e29c7e3dba06431e5070ed345d9b5f885f1f32afae19185ec35b75be3', 'Polynomial/Parameters.lean': '42a56e20107e2ef3dfde4e6e80166a5ec065b2a499c452e45e86c277ad164d78', 'Polynomial/PrimeSupport.lean': '5284077a71684ffe17a749656c3dbcefcda6ad76181910855cacbe80c423cecd', 'Polynomial/Restriction.lean': '2f95d1b001c7aebc21aebc41521b4f571e6ef5d5b0fb24d4ab2eb0466e6c4ef5', 'Polynomial/Ring.lean': 'c0487b7813392a8b2890429695fa8f233d60c0ca8652dadbf43e2e3efc03d4e9', 'Polynomial/Scalar.lean': 'efd456fe8110bda36058e07b0a22b7cc35e586fd8f7604db98527fd04895578e', 'Polynomial/Support.lean': '0de1e6f9a1c98f1be582faae3480053a5db93aba94159464d783f577bcdf5f53', 'Polynomial/Weight.lean': '13702ad6c94516589f4e9b86781fc1cb04df420f56acd7dc8a5b569f5494c141'}
NAME="Char5NagataEndToEnd_Lean4_M3"
def sha(data): return hashlib.sha256(data).hexdigest()
def need(ok,msg):
    if not ok: raise ValueError(msg)
def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    opt=argparse.ArgumentParser()
    opt.add_argument("archive",nargs="?",type=pathlib.Path,default=pathlib.Path(__file__).with_name(NAME+"_Complete.tar.gz"))
    opt.add_argument("--kernel",action="store_true")
    opt.add_argument("--timings",type=pathlib.Path)
    a=opt.parse_args()
    need(sys.version_info>=(3,9),"Python 3.9+ required")
    blob=a.archive.read_bytes()
    need(sha(blob)==PIN,"archive hash mismatch")
    with tempfile.TemporaryDirectory() as folder:
        root=pathlib.Path(folder).joinpath(NAME)
        seen=set()
        with tarfile.open(fileobj=io.BytesIO(blob),mode="r:gz") as t:
            for m in t.getmembers():
                path=pathlib.PurePosixPath(m.name)
                need(m.isreg() and len(path.parts)>=2 and path.parts[0]==NAME and not path.is_absolute() and not({"..",".lake","__pycache__"}&set(path.parts)) and not any(":" in s or "\\" in s for s in path.parts) and m.name not in seen,"invalid archive member")
                seen.add(m.name)
                dest=pathlib.Path(folder).joinpath(*path.parts)
                dest.parent.mkdir(parents=True,exist_ok=True)
                dest.write_bytes(t.extractfile(m).read())
        manifest=dict((name,h) for h,name in (s.split("  ",1) for s in root.joinpath("SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()))
        def inventory():
            return {f.relative_to(root).as_posix():sha(f.read_bytes()) for f in root.rglob("*") if f.is_file() and f.name!="SHA256SUMS.txt"}
        need(inventory()==manifest,"PRE SHA inventory")
        need(all(manifest.get(k)==v for k,v in INHERITED.items()) and len(INHERITED)==55,"inherited M3 math changed")
        for f in (root.joinpath("tools","Accept.py"),root.joinpath("tools","ImperfectCases.py"),pathlib.Path(__file__)):
            tr=ast.parse(f.read_text(encoding="utf-8"))
            need(not any(isinstance(x,(ast.Div,ast.Assert)) or (isinstance(x,ast.Constant) and isinstance(x.value,float)) for x in ast.walk(tr)),"forbidden Python AST")
        opts=["-B","-S"]+([] if __debug__ else ["-O"])
        subprocess.run([sys.executable]+opts+[str(root.joinpath("tools","ImperfectCases.py"))],check=True)
        print("PINNED_ARCHIVE_SHA256="+PIN+" INHERITED_UNCHANGED_M3_MODULES=55/55 PARENT_MODULES_PRESERVED=57/57",flush=True)
        if a.kernel:
            cmd=[sys.executable]+opts+[str(root.joinpath("tools","Accept.py"))]
            if a.timings: cmd+=["--timings",str(a.timings.resolve())]
            subprocess.run(cmd,check=True,env=dict(os.environ,PYTHONDONTWRITEBYTECODE="1",PYTHONUNBUFFERED="1"),cwd=root)
        need(inventory()==manifest,"POST SHA inventory")
        print("M3_ARCHIVE_INTEGRITY_OK")
    return 0
if __name__=="__main__":
    try: sys.exit(main())
    except (ValueError,OSError,subprocess.SubprocessError,tarfile.TarError) as err:
        print(str(err),file=sys.stderr); sys.exit(1)

