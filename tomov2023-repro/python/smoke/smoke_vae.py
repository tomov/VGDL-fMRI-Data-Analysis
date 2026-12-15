"""py3.6 check: pixel-PCA frame preprocessing + VAE encode/decode of a synthetic game frame (untrained weights)."""
import os, sys, tempfile
import numpy as np, torch, cv2
import images_pca, images_vae
frame = (np.random.rand(*images_vae.GAME_SIZE) * 255).astype(np.uint8)
v = images_pca.process_frame(frame)
print('process_frame ->', v.shape)
fn = os.path.join(tempfile.mkdtemp(), 'frame.png'); cv2.imwrite(fn, frame)
img = images_vae.read_image_for_vae(fn)
vae = images_vae.VariationalAutoencoder(latent_dims=images_vae.latent_dims, num_channels=3, last_conv_size=7)
vae.eval()
with torch.no_grad():
    z = vae.encoder(img.unsqueeze(0))
    rec = vae.decoder(z)
print('VAE input', tuple(img.shape), 'latent', tuple(z.shape), 'recon', tuple(rec.shape))
assert z.shape[1] == images_vae.latent_dims == 100
print('RESULT PASS')
