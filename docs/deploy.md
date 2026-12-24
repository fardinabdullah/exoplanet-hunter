# Put the app online

We use Streamlit Community Cloud. It is free and reads the code from GitHub.

1. Open <https://share.streamlit.io> and sign in with GitHub.
2. Choose **Create app**, then **Deploy a public app from GitHub**.
3. Fill in:
   - Repository: `fardinabdullah/exoplanet-hunter`
   - Branch: `main`
   - Main file path: `app/streamlit_app.py`
4. Open **Advanced settings** and choose **Python 3.12**.
5. Choose **Deploy**. The first start takes a few minutes.

The service installs the libraries in `app/requirements.txt`. No password or key
is needed, because all NASA data are public. After every `git push` the app
updates itself. A free app sleeps when nobody uses it; the next visitor wakes it.

## Run it on your own computer

```powershell
streamlit run app/streamlit_app.py
```
