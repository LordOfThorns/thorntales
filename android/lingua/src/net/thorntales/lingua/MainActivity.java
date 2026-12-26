package net.thorntales.lingua;

import android.app.Activity;
import android.content.Intent;
import android.graphics.Color;
import android.net.Uri;
import android.os.Bundle;
import android.view.View;
import android.view.Window;
import android.webkit.JavascriptInterface;
import android.webkit.ValueCallback;
import android.webkit.WebResourceRequest;
import android.webkit.WebSettings;
import android.webkit.WebView;
import android.webkit.WebViewClient;

import org.json.JSONObject;

import java.io.ByteArrayOutputStream;
import java.io.InputStream;

/**
 * Solitaire Lingua: the game runs in a WebView from the bundled assets (the same lingua-game.js
 * as on thorntales.net). Deck files come in through "Open with" / "Share" or the in-app file
 * picker and are handed to the page as text: LinguaApp.receive(text).
 */
public class MainActivity extends Activity {

    private static final int PICK_DECK = 1;
    private static final int MAX_BYTES = 8 * 1024 * 1024;   // decks may carry pictures

    private WebView web;
    private boolean ready;
    private String pending; // a deck that arrived before the page finished loading

    @Override
    protected void onCreate(Bundle state) {
        super.onCreate(state);
        Window w = getWindow();
        w.setStatusBarColor(Color.parseColor("#05060F"));
        w.setNavigationBarColor(Color.parseColor("#05060F"));

        web = new WebView(this);
        web.setBackgroundColor(Color.parseColor("#05060F"));
        setContentView(web);

        WebSettings s = web.getSettings();
        s.setJavaScriptEnabled(true);
        s.setDomStorageEnabled(true);
        s.setAllowFileAccess(true);
        s.setTextZoom(100);

        // long press belongs to the game (translation hint), not to text selection
        web.setLongClickable(false);
        web.setHapticFeedbackEnabled(false);
        web.setOnLongClickListener(new View.OnLongClickListener() {
            @Override
            public boolean onLongClick(View v) { return true; }
        });

        web.addJavascriptInterface(new Bridge(), "LinguaAndroid");
        web.setWebViewClient(new WebViewClient() {
            @Override
            public void onPageFinished(WebView view, String url) {
                ready = true;
                flush();
            }

            @Override
            public boolean shouldOverrideUrlLoading(WebView view, WebResourceRequest req) {
                Uri u = req.getUrl();
                String scheme = u.getScheme();
                if ("http".equals(scheme) || "https".equals(scheme)) {
                    // links to the site open in the browser
                    try { startActivity(new Intent(Intent.ACTION_VIEW, u)); } catch (Exception e) { /* no browser */ }
                    return true;
                }
                return false;
            }
        });

        web.loadUrl("file:///android_asset/index.html");
        handle(getIntent());
    }

    @Override
    protected void onNewIntent(Intent intent) {
        super.onNewIntent(intent);
        setIntent(intent);
        handle(intent);
    }

    private void handle(Intent intent) {
        if (intent == null) return;
        String action = intent.getAction();
        if (Intent.ACTION_VIEW.equals(action) && intent.getData() != null) {
            deliver(read(intent.getData()));
        } else if (Intent.ACTION_SEND.equals(action)) {
            Uri stream = intent.getParcelableExtra(Intent.EXTRA_STREAM);
            if (stream != null) deliver(read(stream));
            else deliver(intent.getStringExtra(Intent.EXTRA_TEXT));
        }
    }

    private String read(Uri uri) {
        try (InputStream in = getContentResolver().openInputStream(uri)) {
            if (in == null) return null;
            ByteArrayOutputStream out = new ByteArrayOutputStream();
            byte[] buf = new byte[16384];
            int n;
            while ((n = in.read(buf)) > 0) {
                out.write(buf, 0, n);
                if (out.size() > MAX_BYTES) return null;
            }
            return out.toString("UTF-8");
        } catch (Exception e) {
            return null;
        }
    }

    private void deliver(String text) {
        if (text == null) text = "";
        pending = text;
        flush();
    }

    private void flush() {
        if (!ready || pending == null) return;
        String js = "window.LinguaApp && LinguaApp.receive(" + JSONObject.quote(pending) + ")";
        pending = null;
        web.evaluateJavascript(js, null);
    }

    @Override
    protected void onActivityResult(int requestCode, int resultCode, Intent data) {
        super.onActivityResult(requestCode, resultCode, data);
        if (requestCode == PICK_DECK && resultCode == RESULT_OK && data != null && data.getData() != null) {
            deliver(read(data.getData()));
        }
    }

    @Override
    public void onBackPressed() {
        // the page decides: from a game back to the deck list, from the list out of the app
        web.evaluateJavascript("window.LinguaApp ? LinguaApp.back() : false", new ValueCallback<String>() {
            @Override
            public void onReceiveValue(String handled) {
                if (!"true".equals(handled)) finish();
            }
        });
    }

    private class Bridge {
        @JavascriptInterface
        public void pickFile() {
            runOnUiThread(new Runnable() {
                @Override
                public void run() {
                    Intent i = new Intent(Intent.ACTION_OPEN_DOCUMENT);
                    i.addCategory(Intent.CATEGORY_OPENABLE);
                    i.setType("*/*");
                    i.putExtra(Intent.EXTRA_MIME_TYPES,
                        new String[] { "application/json", "text/json", "text/plain", "application/octet-stream" });
                    try { startActivityForResult(i, PICK_DECK); } catch (Exception e) { /* no picker */ }
                }
            });
        }
    }
}
