# Put the app online

The app is online at <https://exoplanet-hunter-tess.streamlit.app>. These are the
steps we used. Streamlit Community Cloud is free and reads the code from GitHub.

1. Open <https://share.streamlit.io> and sign in. The first time, fill in the
   short account form.
2. Connect GitHub. An orange warning sign at the top left means that it is not
   connected yet: click it, then **Settings**, then **Sign in with GitHub**, and
   authorize Streamlit. It does not need access to private repositories.
3. Choose **Create app**, then **Deploy a public app from GitHub**.
4. Fill in:
   - Repository: `fardinabdullah/exoplanet-hunter`
   - Branch: `main`
   - Main file path: `app/streamlit_app.py`
   - App URL: the name you want, for example `exoplanet-hunter-tess`. It becomes
     the address of the app.
5. Open **Advanced settings**, choose **Python 3.12**, then **Save**. The default
   is a newer Python, but our library versions are fixed for 3.12.
6. Choose **Deploy** and wait until the app opens.

The service installs the libraries in `app/requirements.txt`. No password or key
is needed, because all NASA data are public.

## Look after the app

- **Find the address:** open the app from the list at <https://share.streamlit.io>
  and copy the address from the browser.
- **Update it:** nothing to do. After every `git push` the app updates itself.
- **Wake it:** a free app sleeps when nobody uses it. The next visitor wakes it
  with one click.
- **Find an error:** open the app while you are signed in, and click **Manage app**
  at the lower right to read its log.

## Run it on your own computer

```powershell
streamlit run app/streamlit_app.py
```
