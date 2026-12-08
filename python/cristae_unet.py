"""Inference architecture from the binary cristae U-Net training script."""


def model_class():
    """Return the checkpoint-compatible two-input, one-output U-Net class."""
    import torch
    import torch.nn as nn

    class ConvBlock(nn.Module):
        def __init__(self,inp,out):
            """Initialize two padded convolution stages.

            Args:
                inp: Input channel count.
                out: Output channel count divisible by four.

            Returns:
                None.
            """
            super().__init__()
            self.layers=nn.Sequential(
                nn.Conv2d(inp,out,3,padding=1,bias=False),nn.GroupNorm(4,out),nn.ReLU(inplace=True),
                nn.Conv2d(out,out,3,padding=1,bias=False),nn.GroupNorm(4,out),nn.ReLU(inplace=True))
        def forward(self, x):
            """Apply the convolution block.

            Args:
                x: NCHW torch feature tensor.

            Returns:
                NCHW output feature tensor with the same spatial size.
            """
            return self.layers(x)

    class UNet(nn.Module):
        def __init__(self,base=16):
            """Initialize the checkpoint-compatible encoder and decoder.

            Args:
                base: Initial channel width, default 16 and divisible by four.

            Returns:
                None.
            """
            super().__init__()
            self.e1=ConvBlock(2,base)
            self.e2=ConvBlock(base,base*2)
            self.e3=ConvBlock(base*2,base*4)
            self.b=ConvBlock(base*4,base*8)
            self.pool=nn.MaxPool2d(2)
            self.u3=nn.ConvTranspose2d(base*8,base*4,2,stride=2)
            self.d3=ConvBlock(base*8,base*4)
            self.u2=nn.ConvTranspose2d(base*4,base*2,2,stride=2)
            self.d2=ConvBlock(base*4,base*2)
            self.u1=nn.ConvTranspose2d(base*2,base,2,stride=2)
            self.d1=ConvBlock(base*2,base)
            self.head=nn.Conv2d(base,1,1)
        def forward(self,x):
            """Predict one logits channel from TEM intensity and a parent ROI.

            Args:
                x: NCHW tensor with two channels and spatial sides divisible by eight.

            Returns:
                Logits tensor with one channel per input image.
            """
            a=self.e1(x);b=self.e2(self.pool(a));c=self.e3(self.pool(b));d=self.b(self.pool(c))
            x=self.d3(torch.cat((self.u3(d),c),1))
            x=self.d2(torch.cat((self.u2(x),b),1))
            x=self.d1(torch.cat((self.u1(x),a),1))
            return self.head(x)
    return UNet
