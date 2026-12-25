"""Exact verifier for Skiba Problem 5.4 (arXiv:2612.33030v1).
Python 3.9+ stdlib only. Zero floats, zero bare assert, pure ASCII, LF.
Catalog input: right-regular generators from GAP SmallGroups 1.5.4 (GAP 4.14.0).
Rebuilds all 166 multiplication tables, subgroup lattices, core-quotient
reachability, partition checks, 4 explicit witnesses, and 10 physical mutants.
"""
import base64
import collections
import hashlib
import itertools
import json
import os
import subprocess
import sys
import tempfile
import zlib
from functools import lru_cache
from math import gcd


def check(test, why):
    if not test:
        raise ValueError(why)


def eq(got, expected, why):
    check(got == expected, (why, got, expected))


def idiv(a, b):
    return divmod(a, b)[0]


DATA = (
    "eNrtXVuS3DgOvFB98CmJZ5nY-19jxcwESKlU7fZrXO1RxMbu2i6RIJAEARAA__knPuLjn3_C__73v8c_Cf8_Pvin"
    "rD8l_bn4n_P-N_3X-_8-ov4t8cv979Lp3-r0XdFYi830qPvfjW_K_mf7bpnH7L-7-M16GLs-Fo2_-d_3v83736-i"
    "ueBPtf95H6OvEl89-kj7v-przuxj7v-a9HV4dNrX_d_qy6-z6F7xr32U7_m6aO7-9c77_c_Ld1BeNXfB132U5dNz"
    "N3ENFINn9bE53yq5-Oi8zfr94FPAv6b9X-vL38fgYm_7X69Yzln8_aNt_3cT8f7RCQf4cB_go4_iEzD4g300IiSm"
    "CSL4cP9PBHuX_Zf5wLQu0tixGjsDm7NvjPnAjMbIffAZQeQCfpj6D00iE9WdMzFOslnBpOjf9F9vNjgB1v8KczdS"
    "njEceVkh2o0DdCr6tKJ8scEDSMbgdQxeHEFdvivHxijbCUs_wJYzPPsPF04Sw88Nnl-LvP_Q1FgsDsL-SeLUnwCk"
    "jxOHbovlFTg1LKb47GB12n-2n5qYgF_uo3ZJHjbYxWhl7LjFmcJfk-P-44JP9_-u2ubVZcLf2A9WrKS66ul7pGhe"
    "_FvrvwoYtkIqFcfC6rLCfPEBjmGoikFiNEJtx9iywmFZqX8JQpsILSB0tZ8ErRyTQOc7oT7SNFDtPwJ16XsJtd2H"
    "LbVi0oCTrK88Q_gA1tiJG7cyCAXTufdjJUR-F6HlOwk9ij4YNiT6ferfRWg9ib4cRG_Qqj_A0V-M0UWExmQc5QT9"
    "l-DERrXU_jShq6k4SAgnQTAZLZQYVjEIjYWUVu2mvr3wKY6l5XcRug2McrYC01GENhJ-2Ex_iND2nYQWErqK0Aws"
    "LMLC7xT9_jNSyt00nZX81D_c_rR-in4QJ5GaqeKrE8r5_jylyaSfdC7zQ5G6gfQ-XfnTh1PMv42nvxqnxV1AslRm"
    "qpk6TZrVefqHpL9-y64kXzsR5n7GbdiYxAAG7GuRHBKt2wZzcfiHvmGzBq4aentwv8TZ-5NaP5l-XRwwp_bfFhj9"
    "IimdbG9bAhekT7mcnejl3yApO0kx4vRsxv_9W9IRHtGMlycuHYSHfQVjIq4U3w-RVNxDBWsAe7riMP0oRHkOASbR"
    "byep_pzgfj1J7Xu2RKdp08ZIYfK6CZx92iYLs3-yyD0B0d_yxhOB0QyJMAQiMBTXZ4_xJW34xj3JFK69dzjLSbQu"
    "4_PI78vJq381IdfcP7nw9jGHNPYiEfkMiRwyIvNT_AJyWsVTWSabtlIhk5yTRoT4vhoPzS02P3YOF_0AJ0c0IeLY"
    "rCbuTXqxyb1M344y_DZxv4xK8PMgUuNqQ-3fb_8ukdFjA8JKlh9HYIrBi-JFSSfONmD5qVljRxI2abZp0zdDEnVa"
    "KqTZB1h_alqPRD8SFgeGG0hnDfwDsZvnuROmsTBMSp-J6Rz3DcgDqT87ef5-1eqDJItxpXII-0S69hGA5k-lhlKX"
    "Zp-Tg0Ydt_uI5RwTsFMh2MT4ogl6GGoFETSE68kYS2ZhIS6BQy02ftH6t3SrEs-BlYx0I43_eLVDuBosvXMsZTPe"
    "kjHiGFZqs405BgznAVeOuI9ndrIJwb4MkwDGhwidy0c4MqLNvuN51s4ZmKs2b-BStmGtkg3TsYypsWjMDL-eJlQy"
    "Uw2iNEbwuKicflP4s9GG5ryZRCYT48LocJ8mWHhW0iMnIHWYRYF6PIGaVe55lJZqGJ-WxjoxgkbkesEILCVOjFiM"
    "EduBEYbEIyOSuT6DEXViRJmDOJGXLABkpz7SElJE2nRP4U6h2ln-lq1RJwcs8uTj3jAdsWm8MnREkv7vXPlrGLHM"
    "PjNQmXntYYhImB6MMEBI82Mbtb-FEeukLE1LbDMikk0fpmNjFZ3tOe6ZaH3aVoVR1ahOYLckEZoyT9B3YcT2ixDx"
    "5RnRzsHE-AjH4xNmPfgz2SGbIWT5ZYwYFtCTM8XvMXUfoFBOIDcPRtiVn05PUQ3zP0U7PUV2suPFTw2FVTHECKzh"
    "65kRXES2UzTJCm9_EyeiBUOzBUMj7fcRGmoa0hgh2BF06RwkJZzisKmq21QcJokuOmPlbTiRhppYFSzqW0gqoTJw"
    "Iu-o2A4N3LKdK8O4jKZpaQEFmWTwAU3XFvmhqxy_EUZuftUTxQcpJ8QBdJanZFcUprZdTfy0celh50Mwd1ITkw_j"
    "asdUUdep6a_hRPlFVtWXPzpi_UWY-NqcyHMORpKGSvCp8v6XVTENkNFJhOrcRy1C5-5eZZlcXWFmbLa8D9WzOfI-"
    "1A7_dMGszCvKMrShvNI-ch2qs5PSxqp2mrKdXftcO8F9otpnyvmseLN9tylAye84SWchvk5BkwTQWzVH7AvDJEjS"
    "0-1MmZXz0LnrMcyhRXD8qOETiNTotY--9NFBba5GbceWCeYcHHgh5kTD3VfmM2995ohl9SsdTJxhCWUory6mdgog"
    "2OjlELtZD0PPksnhIJmcyYA-QV96rhfarzBufya99uHXZ8IjmBbBMnKa5PeoAZfaMXbQkIqAfVIyXewumUx-Zx7_"
    "2S4mD4KxYAWw1h7mxKfFltUMIhIKaS99vqyrhc5_bPw-ZwVdq-Ib2HpZAY15e4-N7SsaOwZY5nr6Qd8Vm69o1dY0"
    "FZShW9KioIdfwxS5g2QZLRO44mQYWA22gKQMqrJts1wszkgNULFcD4xY2k61_WgreGSJpIp-pIIpB1CQpbqwzZaw"
    "Y7T0Dj0TzDjdqMqS1NZJlTFkJKV1UmVScFBersrAva5y0tgxtyr7DlV2edgeNdkhjnzSZKc48tA1tn8738qfF0w5"
    "yMXE0mwG8K3TRLGsWAKUJaX1lKvw-wWzzDEVHjLJM3EwtpmYQVcafXenses308Z9L0mRVdDCWbs2eXHGhINc40Ho"
    "cF9NulAIfnxxRxtTMiKqaf3bzpjVrTLae0GRbh4nC7W6Bbpz4aVbho-bVnIwY92NahjrW8y1gwWn-9Y_umOO51g0"
    "RaYZDucYtksb51iWHbxT9m_umO0Qc6IEwpNZ1ty3z2dlhjM0K4fDAaHTkyfb9q_umDPTNr_2c_OlH6fDwEiE1sQ0"
    "MzDszKTjm8q0Y-zwNwNjsKfo8HcDw5mTzMAok4Hhhz8NDD_82_BjABU6H8UMLEgLGyDjmGzY5fS5irxhpVBuuhhP"
    "UAZZVy19A0yJnptCONl2xtiIXKVtx8NG1MblfhybkUeFAgd_247x4KQOmeTZWglIwSGjazzZnDhjOsV5mNRudlZB"
    "JhcBqbNymyXTKBjmlBfq-hRo_VHV9-N2-LS5A0AmI9kU5bxGCAwu7Ngyf49k4tGTCZeeTJJfcuXImJeTD37McG48"
    "6-D2ZL7Lk_Hg7b-zZ-7z__N7ZgST53uVdLLMeFBR9Z8sMx0T1P7DMqPJDJsztlsyPyCZ8t_wMr-YZMqod2a-WMoP"
    "y1vso4LxGbeVPba2WipLgpOS9z9Z_LLsbIb-KtUJ7BsMRlxZRGlZzaS2kE_X3tujJFX_Lj498yFX997l9x5jqEHq"
    "0u30oDE7KDYjEHKsfQX7PCS0irjSz759XTvVhTZoHsdVGXkKNhd1QKrzRJ1FCub4RAkKHRTYVNA-JMCm7HWSodOg"
    "1LnSiejQWQlmO9KyH2lJy0F-GjyLtHGGHN2ArZygi3zTHF0IdklSkibrNrWZ68X8n30dXUoFAt9_llGJ3453pW2C"
    "uftOthXDEAeZkRFuNnGkTknflC6MpZOB8r1l7KqyTg5PseO3jBJ7T3CMLOiQaX9UFNqHSQTShAgHyDiN3YICkQR4"
    "QWKv0ViIX0gLHPK0tkOC5UTAcYMKKlczM_Rn7ClR65qnds732W1hBQZMXg2wEx-2x2a_u149DWsgpW_568V3KIAI"
    "bv9SqdCMCTkLseTBaoBNqlYxnDSDyarBYx0wMd3Sd45gwil2eouyWW2qndyiauQ2sFJmrAAoAqxpZhqyvLOFNGZN"
    "WaSNEG_LtNykNqi9TANLwXHfblpaWUzIK8QRtSaoNAMsjRLYFkwJWOgJOWP3-foOpDJjgohJy1fdVWxiEsQDnlBZ"
    "BiuprYtFLk2NoJsAdz7MWwDW0woMsGmCVGZfjbGblwFYsgSaRUipTGctVCO40nTQpsoDsCDaVenGFZYlALDbCbAE"
    "Cs9lA2y4ACyB0jlpQBFe68DrIrjOQMFapWERqsvM5jDNZvnL2jPj5NaFQ5VoF2kLjL2JK30pXu6cNFMXcZUqKssc"
    "FgFWyJbNNGwMZ8RO0Z3XiIUk1k4GdMaHgB3KozwBdp0Aa7aamwRpujt_MgiGtZB1ANRrg2C2GIrVFM0WgZsJCRZB"
    "3m6T4DYJPmMS2BVW3AyxMRpkwYRyQCw4VcIM2LjaEvMAbAzGg2UCbBa3-kKa2Mkwfrpt2BuwnwLsMop8UxBig_LT"
    "oNahP8FfIlbKM2NeAHbTOd_pXHQwyg5Ypmu-aloYDq3ctU2xqLTcgL0B-xnArm8G2DghNoW5GpAxoUNohMGbCbCF"
    "CcdlYhAy5yAa55CyQGk30TxenpyuG7DvCVhvDzMAm9h4BVewZ7wq42gxD3URJ58hC0bx4KdNcASsrgtp6HsPrxuw"
    "N2C_Adh2CGtRv1qs9dLtilKxU5z12u2ygM0Ucp29LqWkdH53Fhpg5y5qA64MVs1oZbDqkCsxhfUHe6aI3AgSGG_L"
    "Mni604aIwg3Y9wasUgfy5HWhRlZe1YXbJRU7Afba7YIWlW_liJ3cLhoFqTIm4zbBjdgbsR8jNl7o2PCBjvWYFUKx"
    "r1XsbMbC2D2p2GHFQsc6Yqd2hdtArAntcH1gHtV8fTAkaBwaIhxGgcmP0T-KrVBgx9QMr8k16IuCMuVMcH6lRmYL"
    "JI94MNm0jVCw9o-tozCem82wQuSy3Ih9hVhvHzd0LFlkXCjXsdhsLHgR2ppjsXS8jpEtD8VGJul9HIoNF4GCeBEo"
    "GEg6mLGnMIHjyM1YBgpOZuyN2LdEbL6yCsJrq8A9r0nJXkN2OF6uYyfEuuMVYRW4HXvr2BuxHyO2fInbg1vH3og1"
    "xNY3i8YGy49PzHBxHVvUm28bKhYpO6uSOkzDKnIFIZiKVQQLwnAdm3EEUGwdJvmsY2_P6y0Ru7xZOPZG7I3YjxH7"
    "bjdeZSB2G4g1mU2IXSm7GbEEWFXlMRFLpDGdyxArpEEkQlgG9-7o1hdA7Ltded2IvRH7MWLbm8UK3ugG4fa83rL2"
    "IPgDal58cGrpeyo-6H28SGA-lUvOJDIxvFi_gxJ1UzBqD5jwzdv9fjkmxE5FTG2KblkW8RzdUgL8PL9Kpx5lcCh7"
    "FvyY3iqpyjIlNHNNE2IPjR3DlGlcmfE-SrW8-H2qvZgKIPrxgr1vBCCzudrDYsvU0-NSx5o8tlGI_yyFxMIodFxh"
    "zv0LESiXmy1Yq9bkshi53M-IlRCUU55POeUjlXvOKZ-KD0ZO-ZTLfc4pLzp3Ry53PRYfJCsjlo5FQbuRZlw4KCpv"
    "JuJEzlwYKmuxU3-Q6dwoHt0K0r2pvJ-OvRH7lohNb4bYFzcIEtpBx0p6Bx07JOg61kU44rEuv2WI7fkG4UbsWyI2"
    "X1oF9SOrwGucvBjuhV1wLHLKB6tgrm7qcrp17EeIrQOx7aUU0rnSLL4QQpb5eFVp5iWJbj--G2L9hc826VixyGY_"
    "6Viq2MGqefZZx8ZgnDVmGRW0Y8nOSCa2G7E3Yj-F2EONV8rqQsUXySarIK_ssmzHUWS3yHoyCgpjO_FwJBWYELNV"
    "kGfPC1bBEbFpdcSye4sI6h8F9WMVtX1MNoDZDkRZ-e9Ee8E1QZ4J2gbFJb2x53UjdiB2me1YYICGbDnasS71yYzl"
    "K7vLNWQnOzYZlg41xW5oxWfP60bsjdiXiF3fDLF1ILYNxIqgGbF8beGA2JkmQyypWZWdRcQOgmDGcHkl3VbBl0Ds"
    "Zohd8ZRfs_Z4Fe0L2MArs8FJVvdc3gzwifrysLbS3fNkfwj0HuTVLOTGThY5CM6ZKdyroF-wKUoczWBSk93RAWtb"
    "BiaGLrw2a4CA6bwdElGw6N6rKTDOrr4QdbHcgshLY1yOFWI_k0OPqRlMlcZmz-zVGlvA7e48fVi_YzrdGU9oYO22"
    "Y9A_JK3yCbhjYpMasN6aeVPkXtd3y_EG4W4Gc0JsG3kFmz0RUdTl-RmvSfBLi7Xzr9eAjfYKBe9KM7TfjNhioM6s"
    "clhvxN6I_VT7ouAd4hKfTA3qKqXunI32gtIFMt9uRNCU5zobyfH-lb36lQ1lCTBmHRRr6MqbyGg1rxDPTsd7xgqI"
    "2lVSyqu2awnscuxlQwRB1EGL-1ziAIVscWELYsIh63nVbEd71ktEGfuPlsB2x2OvrYIcn1vEhW-0iDNeFb_RvrhI"
    "tiqAwa7leEtbpYp4S1tOLeKmOjNqjTCwQn1h6YizwuB738pxUeLYaq-UOlxyERIZYAMQcYeLx7CGjg2j41acrNin"
    "1RtStvk-_7T0aCUQAyn5wAM1DluvdWwYOjYOHfui49YTYj_uuJUOcZuTrzEQ-zY6Nh1abjV_xfkSrpdPOl-3NCwX"
    "ORKHG4Sp7WBH7DIhNg2rQI8uBD2GsZnbRfWmxmv0u6jeCg9R-mgFDJXDQh-tsMWB9XdrdMqYH9vTsdJtFby5VTAe"
    "WpKOHZRd69hnGi9vvC7JnBB7pm67EXsj9lOILX5L6wnd8TFqaZn6OuXHhrnOa66lVV6Bp8ci73su9LI6r5yNujrq"
    "vByxd7-COz_2w2zDXN-sEeeN2BuxHyN2ccR6CYLXzFzoWBYIWL-CqZb2pGKV9T21K4hHHatIg_Ur8FraG7E3Yj9G"
    "7PpmiL37Fdw1CB8jdns7q-BtamlvxL4lYtvb6di3qUy8EfuOiC3hzXTsXUt727EfIzbeOvZG7JdCbDpUzTAca70N"
    "L7txqvHW1Nvwuhvn1HjLextOOtb7bvFm4R1jBbdV8JaIzXd060bsl0JsOd_S2mui4XW_gjkH4_Ut7WUaxvmWdrE8"
    "ne1G7AeI9Rdk_YY0lQNS7I5yFkMcL_GNY7H6C3hFmqhZl580uqUIk5UPZ9cTLpqe145XaDhl5GwvoJAvMnLOmIjT"
    "G3jj7Tmv82oDsnoiMz3XJRqFMzrmyS8ROwBiVMyILfFd77xuxL4lYr3Oy2tpnbIryI5nYJzGS8TO4BpkTogdmGKz"
    "luXjnjDloidMvO4J43mE3hNm9XzCQ0-YOvWESRc9YW7EviVi11vHvtKxdSDWLKNokI2j0CsaGWkUeqVR6MVdHfXq"
    "LUjg_qkmxcX6PkIciQZqvhH7ArHb7Hn1GoRkZQZXFQijPGGUGFyWIBxqFOp4K9lrEEZhAmoQyl2DcNcgfKoGobQ3"
    "y-i-EXsj9kPE1uDv1Kc4v1PPRGXodj5Tnzc94cpkZypXZgUrC5hiQAQM5c8UN3OJi6URM_qaLMEWb5KPbpzrIxye"
    "qY_TK_UE7XqyH3OmLROmJ-rL2X5M025x2Mt-tG1WaD_W8U59OLxTb3cHr6tmVpHQnpByWTXDXeRImapmuozL_U79"
    "9Tv1Nd75sXc89ks9VJ9uq-BG7JdBbO1KncXf_QqhU_qAabuTt0O5Zr4_u1sOFSuuVV6-1Gp6sFKsmldK4yyzcwv8"
    "Xy4i-jO0SU0IuOLVmh3084-dWmJRG_DITpkAcn3w7F-0W4J-ACxFaxdaNFTq60_JXPmoibOZpWJiE6GFPT03K_Jd"
    "tbBCo27py6uwp8iIniuQwYvOVwB8QdU8S9RIEIDa6cHJC3L8wpAt-bdhJHs3lxSV5MC-JCWImgSEkZpuO2yiZl9G"
    "jSKoy4enbQVxa19ATQD-OB7nbf2yVvoJhK-aVw6dc7wb6pODgbUDmPyr3e6tBSqxVgCu7ycDYlJNN--y8CbnSTfS"
    "t2iP8NRrc5OJNJOLikSU3h2oRcymsG3QidrUqd2X7-R2-hH86OwMAqKMvkHZb-ZjGJyMgzRocKZWVPYWqgKicQ5a"
    "98g1IlMhHmdaU455PfBsVTIuTaTBM5qK8OtOPOsbBbAebAPnDnWLq2DoBrdx7mGKvMufXMMZwNI9MJs8kzfCCFhQ"
    "-7Fi_CbPyG8yjfwW18Dvaru-VuN0tzUNiP7AYaJKTNKAAG2Wtd2k__q4URqROlL6D0NTI1JHSv_R6merNTbSbOpm"
    "lTZqRKpI6sCEk5KvwjXlOS23RvxvaER7t7AaDpH7Nh_NNmCuh6OZQGQXq_loJhDZZG0-mglEFlBPR7OA2P1fP5qB"
    "wwgNfAPxvwJEv7KXRtyIxEkjpv61gDhpxK4mNwHxoBHR80f9KSeNyMi8V_KbRmSLLALRFGJE8TyDFe0G4n8DiMtk"
    "IwKHOJlnjZhsfenorDTxI5ejRoziX1oOGpFA5NE8aUQBMeoRgeHPIh06OBBVB2V2i4esEGINCr96ijJ57TnK0SKE"
    "CoYudk-1io9qrkm_n-0aCESmMYOR5HUtYnQlLvMNxF8DxPWLaMQbiH85EO1NQPOao1B5aGfLkN_JaeadeDg7zREO"
    "YHzymhMbUZ68ZiCkBqlVkiv3igp4-zJAHHHSf1HQ9CxBX4T3DAKpRyDOPIAYH34zM0u1O-6pL2GWKTN-ot4YHTIF"
    "szM8_oNM_eYwHGWKrkMVG-sgVnJx9pq97WkWEjN1Uz3gMFg36TQDUSImcRMQJeJqXU0NiOQyiZuBKBGDPgciGXwD"
    "8b8CxGhP-AmJiQRPUAQAGnOHHIhkM6mekUg2k-oZibrEBdUHJDKyRKoNieRxgR1QLaLNzuCraes4XhmsfkFCMilp"
    "sHazZr5-LUDeUtCkkkgkb4su7dNiRIC3Utakshhjq6eZ3kj8FUi0p_lWdfowRnr0dRmpfx57jVlZL9IlFnxNVH1-"
    "GefBVxAXxMauXxh-XZUdiKRH04qFgUWYp_Exnjppdu1v4VXm1ZCTcpbJSVPf8pXZlXTipHzlpEpN-VWb5Ms1kZPZ"
    "nWYqR15hcRUVq8i6PGxKFaGuBu8QwtLVHbCniHHkvk0gETogVx0_edMNpt7hznZXVxUy3qdMDKdFu9SipFd59AWq"
    "vVaTdLJLRQtp-z2vh7TtRq9S3KsuWRmFSybvYt1fGbULJm_LMOLOSJvJO1h0HWcQpc3ljZD2OiMxfZFQ4u2v_OX-"
    "SswTElfL55n8lW0k8syZEvMyJnLnZczkzss4kDstY1zz2Ro6veVG4n8AiUt4xCmWGHnGsLd9tIyWVVq82is4RTxi"
    "RihzdZBmoXxzu18EBRJ3gkyKHjCPqJfoIfV1VBLUTaGgnS212UJwZ6m753y6e85Tk-928VyNElw_wcdw5mQ88LIy"
    "t8Qde903cwG0Datl31c2oG1-D-2HtiW5kEk8E9XknImzm3hDVme-6saHgKLl2GziENmN1zBxKMKK4GrFsGLWBe6q"
    "K_dcNjZvndBKm2g53El7pu7hCaB-kTCj88jRDq6Zn1XJysZOJENO3FTnC-MnBegcpQCr20nNkqn6gg24c6JEieBz"
    "WWxgQo9XyuAE9Es3kog5pj12S2mgDmrKgceFrgbALGMq4rpcT5lbiRAtqYRimFXYy9BuETcosb0AbjhA96TH-Y6I"
    "Q3d5HHW7HlKaYKtErAm3SiUwNlNyzmbFD8xVqo0XOC-A2zmJJU7W5sr20VrobG2ybQXs_RKUpJai-My80gI_U9Ym"
    "ivPIaIkLO6yr2FXPZX0XcC_qvX9OtYazQpjifKZawdWOx7pB1LWZqPtdmwE3e6oZN3awTY2NzA3QpAaAz8wiIByL"
    "FW4DXJMKXhKfXWVipyd7FmdVyWJMQiiBvZpeX6WKi5DKaHs0JR7xzE2MZzOAr0k_ygAuUGC4dUE4h10i46Xf58xJ"
    "T1UxFrtc3DD3VJW6mHe0mYsMr6muZ4d9Ki2zxB8_HaJNajaIpqxzOnkJ_nZ1NJ8sFlEZ_YQLojJRJouoTMBuxtHA"
    "1PJqvlNps_Pu5Wf_Km6pFw23nVThNgYDbj0CtxyC7LS6wpNl05TRmh-XRo1OOaS10jk6059Hpr4fcvMCKvP_rRxv"
    "bDzW7RbgIX1JjXsGw_ZkIv4EGMLZQpzy6Cy6NMCgs5G8q00PcqElS5mlX5VYcBA7rJrqicxHibtZ491ZnyWO3IQa"
    "hllzFjrKPqq7-5PozQDfF2PA7YkbF24OICPlgYUjDVpZ4d5JBLrEGeosHga3d5tNv8TK7w6ie2VGGSnW2Qe6h09o"
    "MyfDtodPP1gPYbLoobOSbTF1WqrpRlE86WnBLRuDlwsnwrih2iHFq2gksFCLRHBTq-o-RR3_MQ4PQX1ToTyqAwUw"
    "aGZtgWiCJAaZGdkiRrGZafGBE_HuthjPHuzZZ6vWrKTwbNFy-9YgS4t76WzSLjK2aLE9W7WbrDXYfMO0XWXonTXD"
    "l7HF1tkWQ6l5hL3F99uXPjzD5j2nqia-81FZQR3UsYIl_6h9Z_E0Nxb2YV31nmuKekqwUqdXYHdRGCEC9pH6KWHD"
    "c9csutvA6yqTLYZa0YjU7Ky4c82s4WT0vi5Wv4m4RkVXrwR9Tc-Ijk5a5CcyBpq7H0VPMa5ydPi-YlfKqvGogZ4R"
    "XZ3M50WYJL1YsPO2xX6zLbbNkWxqeQbRSxsyJk4MA44KF7CjZmDAUSEhO3AMAw4KyttAQxjI-7VqIIbVcnDgRnoR"
    "CY2u0bESziNxucpxZAESRQGRA9Z8XZFuY0YBU4aU6TYWuzpITZ5j4VUWbmXoPPLeoEsF0vcrv0JTYDlo3Bu4vwm4"
    "zTu1iaH8DR-BYhV2j4cXa0eyyFRkaIutNZoeX826B6zBIpIkqlm5fVWksZCLK6jezLgpqsDtpDfeWSKIW8xUsPe5"
    "5yDuK8O8jreePs_gcB26fS5wqeNMM8PcblEr7Ju0HioMk1cYToZ58YDjNwzzejTMy7cNc9chLHQ5G-a8h2tmmC9T"
    "FWLyKsTYHs7QRxZkRxWi2UhteqQxj1fTZHCx5pApzk1FOcnCCLK5ihXDkFAGq83yGk4Egy3uRMTwJVXuHbf5z6vc"
    "GCfkRt42ymVcZPeqYzQt3SLzl85bsfAv247EEbgp8L54USf1zMTdPAI3lbtrHdqZt-l03tiOg4Dn9VlNfw9yz-fD"
    "D6EhnM-HaPC1eMZ8PoDVbZwPtdktzvIN5NoVz3SOWcO8ZFSaxy4a7YrHgiHRajS7j0TMGjt5-ZeMnV0vwp_UHU-2"
    "O552vOOZEjZ4KCXFxU-xcmhdi4g_x8otiu4R8adYuUfRLSh-ipVbCJ3BcY-VyxNmIWm7de6tcx25lwkex_DgCMfF"
    "dBEZfI4ePi_geZGnFZxWOCIjFi_pgNhu5N7I3ZH7v_8DjnGAHQ=="
)
HASH = "8d46104c3838761da6f4d31b6d8ed7ef434fe74b8fbfb829b2ca745aea5a03d8"


def database():
    raw = zlib.decompress(base64.urlsafe_b64decode(DATA))
    eq(hashlib.sha256(raw).hexdigest(), HASH, "generator integrity")
    return json.loads(raw)


def regular(n, perm):
    e = tuple(range(n))
    trans = {0: e}
    queue = [0]
    for t in perm:
        eq(tuple(sorted(t)), e, "permutation")
    for x in queue:
        for s in perm:
            u = s[x]
            col = tuple(s[j] for j in trans[x])
            if u not in trans:
                trans[u] = col
                queue.append(u)
            else:
                eq(col, trans[u], "right action is regular")
    eq(len(trans), n, "group order")
    return [tuple(trans[y][x] for y in range(n)) for x in range(n)]


def elems(mask):
    while mask:
        z = mask & -mask
        yield z.bit_length() - 1
        mask ^= z


def inside(a, b):
    return (a & b) == a


def size(a):
    return bin(a).count("1")


@lru_cache(None)
def primes(n):
    return frozenset(
        x for x in range(2, n + 1)
        if n % x == 0 and all(x % i for i in range(2, x))
    )


def blocks(ps):
    if not ps:
        yield ()
        return
    x = ps[0]
    for p in blocks(ps[1:]):
        yield (frozenset([x]),) + p
        for k in range(len(p)):
            yield p[:k] + (p[k] | {x},) + p[k + 1:]


class Audit:
    def __init__(self, table):
        self.t = T = table
        n = len(T)
        self.full = F = (1 << n) - 1
        eq(tuple(T[0]), tuple(range(n)), "left identity")
        self.inv = inv = [r.index(0) for r in T]
        self.cj = cj = [
            [T[T[g][x]][inv[g]] for x in range(n)] for g in range(n)
        ]

        def closure(gs):
            b = 1
            seen = [0]
            for y in seen:
                for g in gs:
                    v = T[y][g]
                    z = 1 << v
                    if not (b & z):
                        b |= z
                        seen.append(v)
            return b

        self.gen = gen = {1: ()}
        todo = [1]
        for h in todo:
            ht = list(elems(h))
            rem = F ^ h
            while rem:
                v = (rem & -rem).bit_length() - 1
                for x in ht:
                    rem &= ~(1 << T[x][v])
                gs = gen[h] + (v,)
                k = closure(gs)
                if k not in gen:
                    gen[k] = gs
                    todo.append(k)
        self.S = S = sorted(gen, key=lambda h: (size(h), h))
        self.sz = sz = {h: size(h) for h in S}
        self.down = {b: [h for h in S if inside(h, b)] for b in S}
        self.ns = {
            b: [
                h for h in self.down[b]
                if all(h & (1 << cj[g][x]) for g in gen[b] for x in gen[h])
            ]
            for b in S
        }
        self.core = {}
        self.U = {}
        for b in S:
            normal = self.ns[b]
            good = {b}
            for h in reversed(normal):
                if any(
                    inside(h, k)
                    and idiv(sz[k], sz[h]) in primes(idiv(sz[k], sz[h]))
                    for k in good
                ):
                    good.add(h)
            self.U[b] = good
            for h in self.down[b]:
                self.core[b, h] = next(
                    k for k in reversed(normal) if inside(k, h)
                )
        self.maxes = [
            h for h in S
            if h != F and not any(h != k and k != F and inside(h, k) for k in S)
        ]
        self.sn = self.reach(lambda b, k: False)
        self.u = self.reach(lambda b, k: k in self.U[b])

    def nilq(self, b, k, p):
        sz = self.sz
        return any(
            inside(k, j)
            and gcd(idiv(sz[j], sz[k]), p) == 1
            and not (primes(idiv(sz[b], sz[j])) - {p})
            for j in self.ns[b]
        )

    def nil(self, b, k):
        return all(
            self.nilq(b, k, p) for p in primes(idiv(self.sz[b], self.sz[k]))
        )

    def local(self, b, k):
        N = self.ns[b]
        T = self.t
        inv = self.inv
        cj = self.cj
        sz = self.sz
        for j in N:
            if not inside(k, j):
                continue
            for h in N:
                if j == h or not inside(j, h) or (idiv(sz[h], sz[j]) % 5):
                    continue
                if any(j != v != h and inside(j, v) and inside(v, h) for v in N):
                    continue
                eq(idiv(sz[h], sz[j]), 5, "5-chief witness")
                for g in elems(b):
                    g2 = T[g][g]
                    if any(
                        not (j & (1 << T[cj[g2][v]][inv[v]]))
                        for v in self.gen[h]
                    ):
                        return False
        return True

    def reach(self, rule):
        good = {self.full}
        for b in reversed(self.S):
            if b not in good:
                continue
            for h in self.down[b]:
                k = self.core[b, h]
                if k == h or rule(b, k):
                    good.add(h)
        return good

    def partitions(self):
        F = self.full
        ps = tuple(sorted(primes(self.sz[F])))
        return [
            self.reach(
                lambda b, k, P=P: any(
                    primes(idiv(self.sz[b], self.sz[k])) <= q for q in P
                )
            )
            for P in blocks(ps)
        ]

    def stats(self, good):
        S = self.S
        fail = 0
        for h, k in itertools.combinations(sorted(good), 2):
            j = next(v for v in S if inside(k | h, v))
            if h & k not in good or j not in good:
                fail += 1
        return (len(S), len(self.sn), len(good), fail, len(set(self.maxes) & good))

    def interval(self):
        F = self.full
        m, = set(self.maxes) & self.good
        eq(self.good, set(self.down[m]) | {F}, "lower ideal plus top")

    def proper_nonnil(self):
        F = self.full
        return {
            idiv(self.sz[b], self.sz[k])
            for b in self.S
            for k in self.ns[b]
            if (b, k) != (F, 1) and not self.nil(b, k)
        }


def explicit(xs, op):
    pos = {x: i for i, x in enumerate(xs)}
    return [tuple(pos[op(x, y)] for y in xs) for x in xs]


def explicit_witnesses():
    F = explicit(
        list(itertools.product(range(5), range(4))),
        lambda x, y: ((x[0] + pow(2, x[1], 5) * y[0]) % 5, (x[1] + y[1]) % 4),
    )

    def comp(x, y):
        return tuple(x[i] for i in y)

    perm4 = list(itertools.permutations(range(4)))
    S = explicit(perm4, comp)
    V = list(itertools.product(range(3), range(3), range(4)))

    def rotation(x, y):
        u, v = y[:2]
        for _ in range(x[2]):
            u, v = -v, u
        return ((x[0] + u) % 3, (x[1] + v) % 3, (x[2] + y[2]) % 4)

    R = explicit(V, rotation)
    ev = [
        x for x in perm4
        if sum(x[i] > x[j] for i, j in itertools.combinations(range(4), 2)) % 2 == 0
    ]
    prod = list(itertools.product(ev, itertools.permutations(range(3))))
    A = explicit(prod, lambda x, y: (comp(x[0], y[0]), comp(x[1], y[1])))
    return (F, S, R, A, prod)


TARGET = {
    (24, 12): (30, 7, 22, 12, 4),
    (36, 9): (38, 8, 29, 0, 1),
    (48, 28): (35, 8, 23, 12, 4),
    (48, 29): (55, 8, 35, 108, 4),
    (48, 30): (52, 19, 40, 12, 4),
    (48, 48): (98, 21, 78, 108, 6),
}
W = [
    (14, 4, 9, 0, 1),
    (30, 7, 11, 0, 1),
    (38, 8, 29, 0, 1),
    (94, 26, 62, 0, 5),
]


def run_core():
    data = database()
    six = {12: 5, 24: 15, 36: 14, 48: 52, 56: 13, 60: 13}
    low = {6: 1, 10: 1, 12: 3, 14: 1, 18: 3, 20: 3, 21: 1, 22: 1}
    found = {}
    seen = collections.Counter()
    nonnil = collections.Counter()
    endpoint = 0
    evidence = []
    fratt = []
    expid = {}
    for n, i, gens in data:
        key = (n, i)
        seen[n] += 1
        eq(i, seen[n], "contiguous numbering")
        a = Audit(regular(n, gens))
        f = a.full
        parts = a.partitions()
        if n <= 23 and not a.nil(f, 1):
            nonnil[n] += 1
            ords = a.proper_nonnil()
            expected = (
                {6} if n == 18 or (n == 12 and len(a.S) != 10)
                else {10} if n == 20 else set()
            )
            eq(ords, expected, ("proper sections", key))
            phi = f
            for h in a.maxes:
                phi &= h
            if n in (12, 18, 20) and a.sz[phi] > 1 and not a.nil(f, phi):
                fratt.append((key, idiv(a.sz[f], a.sz[phi])))
            for p in sorted(primes(n) | {73}):
                Q = a.reach(lambda b, k, p=p: a.nilq(b, k, p))
                check(Q in parts, ("N_p excluded", key, p))
                endpoint += 1
            if n == 20:
                fset = a.reach(a.local)
                if fset not in parts:
                    expid["F20"] = key
                    eq(a.stats(fset), W[0], "F20 db")
        if n in six:
            if key == (60, 5):
                eq(a.ns[f], [1, f], "A5 simple")
                eq(a.u, {1, f}, "A5 K-U")
                eq(a.u, a.sn, "A5 SN")
            if a.u not in parts:
                found[key] = a.stats(a.u)
            evidence.append(
                (key, len(a.S), len(a.sn), len(a.u), [len(s) for s in parts], a.u in parts)
            )
    eq({n: seen[n] for n in six}, six, "six-order groups")
    eq(nonnil, low, "all nonnil <=23")
    eq(sorted(y for x, y in fratt), [6, 6, 10], "Frattini lifts")
    eq(found, TARGET, "six unrepresentable formation rows")
    eq([k for k, v in found.items() if v[3] == 0], [(36, 9)], "closed exceptional")
    eq(expid, {"F20": (20, 3)}, "F20 id")
    F, S, R, A, prod = explicit_witnesses()
    verified = []
    for j, t in enumerate((F, S, R, A)):
        a = Audit(t)
        if j == 0:
            G = a.reach(a.local)
        elif j == 1:
            G = a.reach(lambda b, k: a.nilq(b, k, 3))
        else:
            G = a.u
        a.good = G
        actual = a.stats(G)
        eq(actual, W[j], ("explicit witness", j))
        check(a.sn < G < set(a.S), "strict")
        check(G not in a.partitions(), "no partition")
        if j < 3:
            a.interval()
        else:
            v4 = {p for p, s in prod if all(p[p[x]] == x for x in range(4))}
            m = sum(1 << i for i, (p, s) in enumerate(prod) if p in v4)
            n = sum(
                1 << i for i, (p, s) in enumerate(prod)
                if p in v4 and s == (0, 1, 2)
            )
            lo = set(a.down[m])
            hi = {h for h in a.S if inside(n, h)}
            eq((len(lo), len(hi), len(lo & hi)), (54, 14, 6), "overlap")
            eq(lo | hi, G, "exact two intervals")
        verified.append(actual)
    tests = [
        ("F20-count", verified[0], (14, 4, 10, 0, 1)),
        ("S4-wrong-formation", verified[1], TARGET[(24, 12)]),
        ("36-max", verified[2], (38, 8, 29, 0, 2)),
        ("72-overlap", len(lo & hi), 0),
        ("48.29-fail", found[(48, 29)][3], 12),
        ("missing-48.48", len(found), 5),
        ("wrong-lift", sorted(y for x, y in fratt), [6, 10]),
        ("A5-missing", sum(six.values()), 111),
    ]
    for name, x, y in tests:
        try:
            eq(x, y, name)
        except ValueError:
            continue
        raise ValueError(("negative control undetected", name))
    for k, v in sorted(found.items()):
        print("ROW", k, *v)
    print("EXPLICIT", verified, "INTERVAL", len(lo), len(hi), len(lo & hi))
    print(
        "DATABASE", len(data), "SIX", sum(six.values()),
        "LOW_NONNIL", sum(nonnil.values()), "N_P_TESTS", endpoint, "LIFTS", fratt,
    )
    print(
        "CONTROLS", len(tests), "CENSUS_SHA256",
        hashlib.sha256(repr(evidence).encode("ascii")).hexdigest(),
    )


MUTANTS = [
    ("core-min-instead-of-max", "reversed(normal) if inside(k, h)", "normal if inside(k, h)"),
    ("drop-formation-step", "if k == h or rule(b, k):", "if k == h:"),
    ("wrong-reach-root", "good = {self.full}", "good = {1}"),
    ("local-drop-square", "g2 = T[g][g]", "g2 = g"),
    ("s4-wrong-hall-prime", "a.nilq(b, k, 3)", "a.nilq(b, k, 2)"),
    ("drop-48-48-target", "(48, 48): (98, 21, 78, 108, 6),", ""),
    ("rotation-to-reflection", "u, v = -v, u", "u, v = v, u"),
    ("only-upper-interval", "eq(lo | hi, G,", "eq(hi, G,"),
    ("frattini-union-not-inter", "phi &= h", "phi |= h"),
    ("double-fail-count", "fail += 1", "fail += 2"),
]


def run_mutants():
    src = open(__file__, "r", encoding="ascii").read()
    sep = chr(10) + "MUTANTS = ["
    head, tail = src.split(sep, 1)
    killed = 0
    for name, old, new in MUTANTS:
        check(head.count(old) == 1, ("mutant anchor not unique", name))
        patched = head.replace(old, new, 1) + sep + tail
        fd, path = tempfile.mkstemp(prefix="skiba_mut_", suffix=".py")
        os.close(fd)
        try:
            with open(path, "w", encoding="ascii", newline=chr(10)) as fh:
                fh.write(patched)
            flags = ["-B", "-S", "-O"] if not __debug__ else ["-B", "-S"]
            proc = subprocess.run(
                [sys.executable] + flags + [path, "--probe"],
                capture_output=True,
                timeout=30,
            )
            check(proc.returncode != 0, ("mutant survived", name))
            killed += 1
        finally:
            if os.path.exists(path):
                os.remove(path)
    print("PHYSICAL_MUTANTS_KILLED", killed, "OF", len(MUTANTS))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    run_core()
    if "--probe" not in sys.argv[1:]:
        run_mutants()
        print("PASS: SKIBA_PROBLEM_5_4_VERIFIED")


if __name__ == "__main__":
    main()
